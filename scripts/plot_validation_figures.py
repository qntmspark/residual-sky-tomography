
"""Detector response and matched-observation figures for the validation release."""

import argparse
import json
from pathlib import Path
import tarfile
from types import SimpleNamespace

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u
import numpy as np

from hermes_lhaaso import vectors
from plot_final_figures import BLUE, DARK, RED, bounds, car_strip, extent, map_panel, panel, sky_cube
from plot_release_figures import DIVERGE, integral_piecewise, read, save


ROOT = Path(__file__).resolve().parents[1]


def weighted_car_rebin(field, latitude_edges, factor):
    """Average intensity over solid angle in aligned CAR blocks."""
    n, m = field.shape
    if n % factor or m % factor or len(latitude_edges) != n + 1:
        raise ValueError("CAR blocks must tile the native coordinates")
    area = np.diff(np.sin(np.deg2rad(latitude_edges)))[:, None]
    weighted = (field * area).reshape(n//factor, factor, m//factor, factor).sum(axis=(1, 3))
    weight = (area.reshape(n//factor, factor).sum(axis=1) * factor)[:, None]
    return weighted / weight


def ratio(c, r):
    return np.divide(r - c, r + c, out=np.zeros_like(r, dtype=float), where=(r+c) > 0)


def response_arrays(a):
    lon = np.arange(-89.875, 90., .25)
    lat = np.arange(-11.875, 12., .25)
    field = []
    for family in ("base", "radial"):
        model = f"calibrated_{family}"
        path = a.new/f"bank/{model}_1024/h2_{model}_1024.fits"
        energy = fits.getdata(path, 1).field(0)
        intensity = car_strip(sky_cube(a.new, model), lon, lat)
        integral = integral_piecewise(energy, intensity, 10000., 31622.7766017)
        field.append(weighted_car_rebin(integral, np.linspace(-12, 12, len(lat)+1), 4))
    recipes = [("True hadronic intensity", field)]
    for event_type in ("PSF0", "PSF3"):
        values = []
        for member in ("base", "radial"):
            values.append(sum(fits.getdata(a.new/f"fold_{event_type}/{gas}_calibrated_{member}_1024/prediction.fits"
                                          )[4:8].sum(axis=0, dtype=float) for gas in ("hi", "h2")))
        with fits.open(a.new/f"selections/{event_type}/counts.fits") as doc:
            wcs_bounds = bounds(doc[0])
            np.testing.assert_allclose(wcs_bounds, [90,-90,-12,12], atol=1e-5)
        # The instrument CAR has descending longitude, so align it with the true sky.
        recipes.append((f"{event_type} expected counts", [x[:, ::-1] for x in values]))
    return recipes


def response(a, profiles_file=None):
    recipes = response_arrays(a)
    fig = plt.figure(figsize=(7.05, 4.7), layout="constrained")
    grid = fig.add_gridspec(4, 2, height_ratios=(1., 1., 1., 1.52))
    axes = [fig.add_subplot(grid[i, :]) for i in range(3)]
    image = None
    for i, (ax, (name, (c, r))) in enumerate(zip(axes, recipes)):
        image = map_panel(ax, ratio(c,r), (-90,90,-12,12), cmap=DIVERGE,
                          norm=TwoSlopeNorm(0, -.32, .32), axis=False)
        panel(ax, "abc"[i], name)
        ax.set(xticks=[-60,-30,0,30,60], yticks=[-8,0,8], ylabel="$b$ [deg]")
        ax.tick_params(labelleft=True,labelbottom=i==2)
    axes[-1].set_xlabel("Galactic longitude [deg]")
    fig.colorbar(image, ax=axes, pad=.016, shrink=.92, label=r"$(r-c)/(r+c)$")
    profiles = [fig.add_subplot(grid[-1, i]) for i in range(2)]
    l = np.arange(-89.5,90.)
    b = np.arange(-11.5,12.)
    solid = np.diff(np.sin(np.deg2rad(np.arange(-12.,13.))))[:,None]
    latitude_reference = None
    plotted = {}
    for j, ((name, models), color, style) in enumerate(zip(recipes,(DARK,BLUE,RED),("-", "--", ":"))):
        weighted = [x*solid if j==0 else x for x in models]
        xy = [ratio(*[x[abs(b)<2].sum(axis=0) for x in weighted]),
              ratio(*[x[:,abs(l)<30].sum(axis=1) for x in weighted])]
        plotted[name] = {'longitude':xy[0].tolist(),'latitude':xy[1].tolist()}
        profiles[0].plot(l,xy[0],color=color,ls=style,label=name.split()[0],lw=1.1)
        if j == 0:
            latitude_reference = xy[1]
        else:
            shift=xy[1]-latitude_reference
            plotted[name]['maximum_absolute_latitude_change']=float(np.max(abs(shift)))
            profiles[1].plot(b,1000*shift,color=color,ls=style,
                             label=name.split()[0],lw=1.25)
    for i, ax in enumerate(profiles):
        ax.axhline(0,color="#76818e",lw=.55)
        ax.set(xlabel=("Galactic longitude [deg]","Galactic latitude [deg]")[i])
        panel(ax,"de"[i],(r"$|b|<2^\circ$",r"$|l|<30^\circ$")[i])
    profiles[0].set(xlim=(90,-90),ylabel="Aperture contrast")
    profiles[0].legend(loc="upper left",frameon=False,ncols=3,fontsize=6.2)
    profiles[1].set_ylabel(r"Change vs. true [$10^{-3}$]")
    if profiles_file:
        profiles_file.write_text(json.dumps({"longitude_deg":l.tolist(),"latitude_deg":b.tolist(),
                                             "curves":plotted},indent=2)+"\n",encoding="utf-8")
    return fig


def apertures(ax, a, path, entry, color_norm):
    d = .125
    longitude = np.arange(12+d/2, 238, d)
    latitude = np.arange(-7+d/2, 7, d)
    lon, lat = np.meshgrid(longitude, latitude)
    inside = (lon >= 15) & (lon < 235) & (abs(lat) < 5)
    with tarfile.open(path) as archive:
        circles = np.loadtxt(archive.extractfile(entry))
    center = SkyCoord(ra=circles[:,0]*u.deg,dec=circles[:,1]*u.deg).galactic
    cells = vectors(SkyCoord(l=lon[inside]*u.deg,b=lat[inside]*u.deg,frame="galactic"))
    # Use the same spherical-circle inclusion as the matched likelihood geometry.
    excluded = np.zeros(lon.shape, dtype=bool)
    excluded[inside] = np.any(np.column_stack(
        [cells @ point >= cutoff for point, cutoff in zip(vectors(center),np.cos(np.deg2rad(circles[:,2])))]
    ), axis=1)
    extent_plot = extent(longitude, latitude)
    template = car_strip(sky_cube(a.new,"calibrated_radial")[4],longitude,latitude)
    image = map_panel(ax, np.ma.masked_where(~inside | excluded, template),extent_plot,
                      cmap="cividis",norm=color_norm,axis=False)
    map_panel(ax, np.ma.masked_where(~excluded, excluded),extent_plot,
              cmap=ListedColormap(["#e1e5eb"]),axis=False)
    ax.vlines([15,125,235],-5,5,color="#485467",lw=.6)
    ax.hlines([-5,5],15,235,color="#485467",lw=.6)
    ax.set(xlim=(238,12),xticks=[25,75,125,175,225],yticks=[-4,0,4],ylabel="$b$ [deg]")
    ax.tick_params(labelleft=True)
    return image


def wcda_mask_curve(a):
    record = read(a.validation/"population_consistency.json")
    with np.load(a.validation/"wcda_inner_joint_realizations.npz") as data:
        summed = data["class_intensity"].sum(axis=1)
        np.testing.assert_allclose(summed,data["joint_intensity"],atol=0,rtol=0)
        expected = np.quantile(summed,[.1,.5,.9],axis=0)
        np.testing.assert_allclose(expected,record["wcda_inner_joint_differential_intensity_quantiles"])
        return data["energy_TeV"],expected


def photons(a):
    matched = read(a.current/"matched/matched_photons.json")["geometric_coverage_and_profiles"]
    tev = read(a.current/"tev_ensemble/tev_nuclear_scenarios.json")
    population_energy, population_interval = wcda_mask_curve(a)
    fig = plt.figure(figsize=(7.05, 5.03), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=(.61, .61, 3.52))
    axes = [fig.add_subplot(grid[i,:]) for i in range(2)]
    scale = LogNorm(1.4e-12,6e-10)
    for j,(ax,survey,path,entry) in enumerate(zip(axes,("WCDA","KM2A"),
         (a.wcda,a.previous/"lhaaso/km2a-source-v2.tar.gz"),("anc/Mask.txt","anc/mask.txt"))):
        image = apertures(ax,a,path,entry,scale)
        panel(ax,"ab"[j],f"{survey} aperture at 10 GeV true brightness")
        ax.tick_params(labelbottom=j==1)
    axes[1].set_xlabel("Galactic longitude [deg]")
    axes[1].set_title("Gray: source exclusion",loc="right",fontsize=6.8,pad=5)
    fig.colorbar(image,ax=axes,pad=.013,extend="both",label=r"$I_\gamma(10\,{\rm GeV})$")
    alert = "#694f8a"
    plots = [fig.add_subplot(grid[-1,i]) for i in range(2)]
    for j, (ax,region) in enumerate(zip(plots,("inner","outer"))):
        for instrument,marker,style in (("WCDA","o","-"),("KM2A","s","--")):
            pts = tev["observed"][instrument][region]
            e = np.asarray(pts["mean_energy_TeV"])
            y = e**2*np.asarray(pts["flux"])
            stat = e**2*np.asarray([pts["stat_error_lower"],pts["stat_error_upper"]])
            syst = e**2*np.asarray(pts["systematic_error"])
            hi = np.asarray(pts.get("is_upper_limit",np.zeros(len(e),bool)),bool)
            ax.errorbar(e[~hi],y[~hi],yerr=syst[~hi],fmt="none",capsize=2.25,lw=1.4,color="#aab8c7",zorder=2)
            if np.any(hi):
                ax.errorbar(e[hi],y[hi],yerr=.27*y[hi],uplims=True,fmt=marker,color=DARK,ms=3.3,zorder=5)
            ax.errorbar(e[~hi],y[~hi],yerr=stat[:,~hi],fmt=marker,ms=3.5,capsize=1.65,lw=.72,
                        color=DARK,mfc=DARK if instrument=="WCDA" else "white",zorder=5,label=instrument)
            for name,member,color in (("conventional","base",BLUE),("radial","radial",RED)):
                m = matched[region][instrument]["0.8"]["models"][f"calibrated_{member}"]
                norm = m["LAT"]["normalization"]
                lo,hi = m["LAT"]["conditional_3p84_range"]
                lat = m["GeV_intensity_at_unit_scale"]
                x = np.asarray(lat["energy_TeV"])
                show = (x>=.00316227766)&(x<=.3162277661)
                x, z = x[show],np.asarray(lat["total_hadronic_per_TeV_cm2_s_sr"])[show]*x[show]**2
                ax.fill_between(x,lo*z,hi*z,color=color,alpha=.22,lw=0,zorder=2)
                marks = (dict(marker="D", markersize=2.2, markerfacecolor="white",
                              markeredgewidth=.65, markevery=(1, 3)) if name == "radial" else {})
                ax.plot(x,norm*z,color=color,ls=style,lw=1.04,**marks)
                survey = tev["models"][name]["survey"][instrument]["regions"][region]
                t = np.asarray(survey["energy_TeV"])
                template = np.asarray(survey["hadronic_intensity_per_TeV_cm2_s_sr"])
                ax.plot(t,norm*t**2*template,color=color,ls=style,lw=1.04,**marks)
                if region=="inner" and instrument=="WCDA" and member=="base":
                    np.testing.assert_allclose(t,population_energy)
                    band = t**2*(norm*template[None,:]+population_interval)
                    ax.fill_between(t,band[0],band[2],color=alert,alpha=.25,lw=0,zorder=2)
                    ax.plot(t,band[1],color=alert,lw=1.1,zorder=3,ls="-.",label="+ joint source scenario")
        ax.axvspan(.003162,.316228,color="#708397",alpha=.065,lw=0,zorder=0)
        ax.text(.075,.949,"LAT fit energies",ha="left",va="top",transform=ax.transAxes,fontsize=7.1,color=DARK)
        ax.set(xscale="log",yscale="log",xlim=(.0025,1100),ylim=(4e-14,5e-9),xlabel="Photon energy [TeV]")
        panel(ax,"cd"[j],f"{region.title()} Galaxy  |  "+("15°–125°","125°–235°")[j])
        ax.tick_params(axis="both", which="both", direction="in", top=True, right=True)
        ax.tick_params(which="minor", length=2.1, width=.49)
        ax.tick_params(which="major", length=3.7, width=.6)
        ax.grid(axis="y", which="major", alpha=.14, lw=.5)
    legend_objects, legend_labels = plots[0].get_legend_handles_labels()
    found = dict(zip(legend_labels, legend_objects))
    handles = [Line2D([0],[0],color=BLUE,lw=1,label="Conventional"),
               Line2D([0],[0],color=RED,lw=1,marker="D",markersize=2.35,
                      markerfacecolor="white",markeredgewidth=.65,label="Radial"),
               found["WCDA"], found["KM2A"], found["+ joint source scenario"]]
    fig.legend(handles=handles, loc="outside lower center", ncols=5, frameon=False,
               handlelength=2.25, columnspacing=1.55, fontsize=7.2)
    plots[0].set_ylabel(r"$E^2 I_\gamma$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    plots[1].tick_params(labelleft=False)
    return fig


def worlds(a):
    from plot_final_diagnostics import discrepancy_figure
    fig = discrepancy_figure(a)
    ax = next(x for x in fig.axes if "Refitted count worlds" in x.get_title(loc="left"))
    next(t for t in ax.texts if t.get_text()=="observed").remove()
    reference = next(line for line in ax.lines if line.get_linestyle()=="--")
    reference.set_label("Observed grid change")
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(label) for label in ("Released", "Calibrated", "Observed grid change")]
    ax.legend([handles[i] for i in order],[labels[i] for i in order],
              loc="upper right",ncols=3,frameon=False,borderaxespad=.6)
    ax.set_ylim(3.52,-.99)
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--wcda",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--response-profiles",type=Path)
    p.add_argument("--only",type=int,nargs="+",choices=(4,6,8),default=(4,6,8))
    opts = p.parse_args()
    a = SimpleNamespace(new=opts.cache/"cycle4",previous=opts.cache/"cycle3",
                        current=ROOT/"results/cycle4",validation=ROOT/"results/validation",
                        wcda=opts.wcda)
    recipes = {4:(response,"response"),6:(photons,"photons"),8:(worlds,"worlds")}
    for n in opts.only:
        fun, name = recipes[n]
        fig=fun(a,opts.response_profiles) if n==4 else fun(a)
        save(fig,opts.out,f"fig{n:02d}_{name}")


if __name__ == "__main__":
    main()
