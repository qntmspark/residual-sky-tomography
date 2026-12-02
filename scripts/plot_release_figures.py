"""Revised astronomy figures rendered from the native and portable research products."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from matplotlib.colors import AsinhNorm, LogNorm, TwoSlopeNorm
from scipy.special import xlogy

from plot_final_figures import BLUE, DARK, RED, bounds, car_strip, extent, grouped, map_panel, panel, proton_field, signed, sky_cube

ROOT = Path(__file__).resolve().parent.parent
DIVERGE = plt.colormaps["RdBu_r"].with_extremes(bad="#c5cbd1")
COUNTS = plt.colormaps["magma"].with_extremes(bad="#c5cbd1")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(fig, folder, stem):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / stem
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)
    print(stem, flush=True)


def mollweide(ax, image, x, y, norm, cmap="magma"):
    plot = ax.pcolormesh(np.deg2rad(-x), np.deg2rad(y), image, shading="auto",
                         cmap=cmap, norm=norm, rasterized=True)
    ax.grid(alpha=.24, color="white", lw=.55)
    ax.set_xticks(np.deg2rad([-120,-60,0,60,120]),
                  ["120°", "60°", "0°", "−60°", "−120°"])
    ax.set_yticks(np.deg2rad([-60,-30,30,60]))
    return plot


def atlas(a, full=False):
    with fits.open(a.new/"results/production/calibrated_base_full.fits") as f:
        y, mu = grouped(f[0].data), grouped(f["PREDICTION"].data)
        retain, area = f["SOURCE_KEEP"].data, bounds(f[0])
    if full:
        return atlas_count_grid(y, mu, retain, area)
    galaxy = sky_cube(a.new, "calibrated_base")[4]
    x, b = np.arange(-179.75,180,.5), np.arange(-89.75,90,.5)
    allsky = car_strip(galaxy,x,b)
    fig = plt.figure(figsize=(7.05,4.35),layout="constrained")
    grid = fig.add_gridspec(3,3,height_ratios=(2.25,1,1))
    ax = fig.add_subplot(grid[0,:], projection="mollweide")
    im = mollweide(ax, allsky, x, b, LogNorm(*np.quantile(allsky[allsky>0],[.01,.997])))
    l = np.r_[np.linspace(-90,90,200),np.full(20,90),np.linspace(90,-90,200),np.full(20,-90)]
    lat = np.r_[np.full(200,-12),np.linspace(-12,12,20),np.full(200,12),np.linspace(12,-12,20)]
    ax.plot(np.deg2rad(-l),np.deg2rad(lat),color="#69e2d4",lw=1.1)
    ax.set_title("True 10 GeV hadronic intensity and LAT likelihood footprint")
    fig.colorbar(im,ax=ax,pad=.024,shrink=.85,label=r"$I_\gamma$ [ph cm$^{-2}$ s$^{-1}$ sr$^{-1}$ MeV$^{-1}$]")
    plot_counts(fig, grid[1:, :], y, mu, retain, area, (0, 2))
    return fig


def atlas_count_grid(y, mu, retain, area):
    fig = plt.figure(figsize=(7.05, 5.35), layout="constrained")
    plot_counts(fig, fig.add_gridspec(4, 3)[:, :], y, mu, retain, area, range(4))
    return fig


def plot_counts(fig, grid, y, mu, retain, area, bands):
    labels = ("3.16–10", "10–31.6", "31.6–100", "100–316")
    rows = grid.subgridspec(len(bands), 3)
    for i, idx in enumerate(bands):
        band = labels[idx]
        last = i == len(bands)-1
        res = np.sign(y[idx]-mu[idx])*np.sqrt(np.maximum(0,2*(mu[idx]-y[idx]+xlogy(y[idx], y[idx]/mu[idx]))))
        scale=AsinhNorm(linear_width=1.0, vmin=0, vmax=np.quantile(y[idx],.992))
        row=[]
        for j,(v,name) in enumerate(zip((y[idx],mu[idx],res),("Observed counts","Predicted counts","Signed deviance residual"))):
            ax=fig.add_subplot(rows[i, j]); row.append(ax)
            c=map_panel(ax,v,area,cmap=COUNTS if j<2 else DIVERGE,
                        norm=scale if j<2 else TwoSlopeNorm(0,-4.5,4.5),axis=False)
            ax.contour(retain,[.5],extent=area,origin="lower",colors="#5ee8d9" if j<2 else DARK,
                       linewidths=.38, alpha=.74)
            ax.set_xticks([-60,0,60]); ax.set_yticks([-8,0,8])
            ax.tick_params(labelbottom=last,labelleft=j==0)
            if j==0:
                ax.set_ylabel("$b$ [deg]")
                ax.text(.025,.91,f"{band} GeV",transform=ax.transAxes,ha="left",va="top",
                        color="white",fontsize=7,bbox={"facecolor":DARK,"edgecolor":"none","alpha":.79,"pad":1.6})
            if last: ax.set_xlabel("$l$ [deg]")
            if i==0: ax.set_title(name)
            if j==1:
                start = 1 if scale.vmax >= 100 else 0
                ticks = [0] + [10**k for k in range(start, int(np.log10(scale.vmax)) + 1)]
                bar = fig.colorbar(c,ax=row,shrink=.9,pad=.014,ticks=ticks)
                bar.ax.set_yticklabels([str(v) for v in ticks])
                bar.ax.minorticks_off()
                bar.ax.tick_params(labelsize=7)
            if j==2: fig.colorbar(c,ax=ax,shrink=.9,pad=.014)



def transport(a):
    cases=[proton_field(a.previous/"propagation_refined"/m/"output/model.fits.gz")
           for m in ("conventional","radial")]
    r,z,energy,base=cases[0]; alt=cases[1][-1]
    j=np.argmin(abs(np.log(energy/100)))
    reference=np.interp(8.3,r,base[len(z)//2,:,j])
    fig,axs=plt.subplot_mosaic([["base","base","base","radial","radial","radial"],
                               ["low","low","mid","mid","high","high"]],
                              figsize=(7.05,4.05),layout="constrained")
    for name,field,title in (("base",base,"Conventional proton density"),
                             ("radial",alt,"Radial proton density")):
        ax=axs[name]
        im=ax.pcolormesh(r,z,np.ma.masked_less_equal(field[...,j],0)/reference,
                         shading="nearest",cmap="magma",norm=LogNorm(.012,4.5),rasterized=True)
        ax.plot(8.3,0,marker="+",color="white",ms=7)
        ax.set(xlim=(0,12),ylim=(z[0],z[-1]),ylabel="$z$ [kpc]",xlabel="$R$ [kpc]",title=title)
    fig.colorbar(im,ax=[axs["base"],axs["radial"]],label=rf"$n_p/n_{{p,\odot,c}}$ at {energy[j]:.0f} GeV")
    for key,target in zip(("low","mid","high"),(30,300,3000)):
        j=np.argmin(abs(np.log(energy/target)))
        ok=(base[...,j]>0)&(alt[...,j]>0)
        ratio=np.log10(np.divide(alt[...,j],base[...,j],out=np.ones_like(alt[...,j]),where=ok))
        ax=axs[key]
        im=ax.pcolormesh(r,z,np.ma.masked_where(~ok,ratio),cmap=DIVERGE,
                         norm=TwoSlopeNorm(0,-.5,.5),shading="nearest",rasterized=True)
        ax.plot(8.3,0,marker="+",color=DARK,ms=6)
        ax.set(xlim=(0,12),ylim=(z[0],z[-1]),xlabel="$R$ [kpc]",
               ylabel="$z$ [kpc]" if key=="low" else "",title=f"{energy[j]:.0f} GeV")
        if key!="low": ax.tick_params(labelleft=False)
    fig.colorbar(im,ax=[axs[k] for k in ("low","mid","high")],label=r"$\log_{10}(n_{p,r}/n_{p,c})$")
    return fig


def early_fields(profile_dir):
    """Preserve native CAR orientation and exact bin-additive longitude sums."""
    with np.load(profile_dir/"local_deviance.npz") as arr:
        tied=arr["calibrated_retained_physical_mixture"]
        four=arr["calibrated_retained_gas_and_spectral"]
    if not np.array_equal(np.isfinite(tied),np.isfinite(four)):
        raise ValueError("Mismatched source-retained footprints")
    data=read(profile_dir/"profile.json")["results"]["calibrated"]["retained"]["levels"]["1024"]
    delta=four-tied
    checks=[data["profiles"][k]["delta_deviance"] for k in ("physical_mixture","gas_and_spectral")]
    np.testing.assert_allclose([np.nansum(tied),np.nansum(four),np.nansum(delta)],
                               [*checks,checks[1]-checks[0]],atol=1e-7,rtol=0)
    return tied,four,delta


def profile(a):
    data=early_fields(a.early)
    shape=data[0].shape
    lon=89.5-np.arange(shape[-1]); lat=np.arange(shape[-2])-11.5
    valid=np.isfinite(data[0]).any(axis=0)
    maps=[np.where(valid,np.nansum(f,axis=0),np.nan) for f in data]
    fig,axes=plt.subplots(4,1,figsize=(7.05,5.05),layout="constrained",
                         height_ratios=(1,1,1,1.42),sharex=True)
    for k,(ax,m,name) in enumerate(zip(axes[:3],maps,("Tied physical mixture",
                                         "Four-band physical mixture","Four-band minus tied"))):
        im=map_panel(ax,m,extent(lon,lat),cmap=DIVERGE,
                     norm=signed(np.stack(maps[:2]),98.8) if k<2 else signed(m,98.8),axis=False)
        ax.tick_params(labelleft=True)
        ax.set_yticks([-8,0,8]); ax.set_ylabel("$b$ [deg]")
        panel(ax,chr(97+k),name+rf"   $\Delta D = {np.nansum(m):+.2f}$")
        if k==1: fig.colorbar(im,ax=axes[:2],shrink=.9,pad=.02,label=r"Local $\Delta D$")
        if k==2: fig.colorbar(im,ax=ax,shrink=.9,pad=.02,label=r"Change in $\Delta D$")
    ax=axes[3]
    bands=grouped(data[2])
    edges=np.linspace(90,-90,19)
    totals=np.nansum(bands.reshape(4,24,18,10),axis=(1,3))
    np.testing.assert_allclose(totals.sum(),np.nansum(data[2]),atol=1e-10,rtol=0)
    ax.stairs(totals.sum(axis=0),edges,linewidth=1.65,color=DARK,label="All bands")
    ax.stairs(totals[2],edges,color=BLUE,lw=.95,label="31.6–100 GeV")
    ax.stairs(totals[3],edges,color=RED,lw=.95,label="100–316 GeV")
    ax.axhline(0,color="#55606d",lw=.55); ax.axvline(0,color="#a4adb7",lw=.6,ls=":")
    ax.set_ylabel(r"Shift per $10^\circ$")
    ax.set_xlabel("Galactic longitude [deg]"); ax.set_xlim(90,-90)
    ax.legend(frameon=False,ncols=3,loc="lower right")
    panel(ax,"d","Additive longitude profile")
    return fig


def integral_piecewise(energy, flux, low, high):
    """Integrate positive differential intensity using power laws between nodes."""
    energy=np.asarray(energy,dtype=float)
    keep=(energy>=low*(1-1e-9))&(energy<=high*(1+1e-9))
    e=energy[keep]; y=np.asarray(flux,dtype=float)[keep]
    if not (np.isclose(e[0],low) and np.isclose(e[-1],high) and np.all(y>=0)):
        raise ValueError("Requested bounds must coincide with available energy nodes")
    lower,upper=y[:-1],y[1:]
    ratio=np.log(e[1:]/e[:-1]).reshape((-1,)+(1,)*(y.ndim-1))
    good=(lower>0)&(upper>0)
    p=np.log(np.divide(upper,lower,out=np.ones_like(lower),where=good))/ratio+1
    factor=np.divide(np.expm1(p*ratio),p,out=np.broadcast_to(ratio,p.shape).copy(),where=abs(p)>1e-10)
    initial=e[:-1].reshape((-1,)+(1,)*(y.ndim-1))
    power=lower*initial*factor
    linear=.5*(lower+upper)*initial*np.expm1(ratio)
    return np.where(good,power,linear).sum(axis=0)


def response(a):
    fig,axs=plt.subplot_mosaic([["face","section"],["sky","sky"],["p0","p0"],["p3","p3"]],
                              figsize=(7.05,5.5),height_ratios=(1.9,.78,.78,.8),layout="constrained")
    r,z,en,rho=proton_field(a.previous/"propagation_refined/radial/output/model.fits.gz")
    j=np.argmin(abs(np.log(en/100))); field=rho[...,j]; mid=field[len(z)//2]
    local=np.interp(8.3,r,mid); scale=LogNorm(.02,4.5)
    x=np.linspace(-12,12,380); X,Y=np.meshgrid(x,x)
    ax=axs["face"]
    im=ax.imshow(np.interp(np.hypot(X,Y),r,mid,right=np.nan)/local,cmap="magma",
                 extent=(-12,12,-12,12),origin="lower",norm=scale,rasterized=True)
    ax.plot(8.3,0,marker="*",mec=DARK,color="#4de8da",ms=9)
    for angle in (0,25,55):
        t=np.linspace(0,23,240); lx=8.3-t*np.cos(np.deg2rad(angle)); ly=t*np.sin(np.deg2rad(angle))
        ok=np.hypot(lx,ly)<10.8
        ax.plot(lx[ok],ly[ok],color="#63ecdf",lw=.9,ls="--")
        ax.annotate(f"{angle}°",(lx[ok][-1],ly[ok][-1]),xytext=(3,-1),textcoords="offset points",
                    color="white",ha="left",va="top")
    ax.set(xlabel="$x$ [kpc]",ylabel="$y$ [kpc]",title="Midplane and lines of sight")
    ax=axs["section"]
    im=ax.pcolormesh(r,z,np.ma.masked_less_equal(field,0)/local,cmap="magma",norm=scale,
                     shading="nearest",rasterized=True)
    ax.plot(8.3,0.,marker="*",color="#4de8da",mec=DARK,ms=9)
    for b in (-8,0,8):
        xx=np.linspace(8.3,0,90); zz=(8.3-xx)*np.tan(np.deg2rad(b))
        ax.plot(xx,zz,ls="--",color="#63ecdf",lw=.8)
    ax.set(xlim=(0,12),ylim=(z[0],z[-1]),xlabel="$R$ [kpc]",ylabel="$z$ [kpc]",
           title="Meridional section toward the centre")
    fig.colorbar(im,ax=[axs["face"],axs["section"]],shrink=.95,label=r"$n_p/n_{p,\odot}$")
    longitude=np.arange(-89.875,90,.25); latitude=np.arange(-11.875,12,.25)
    values=[]
    for family in ("base","radial"):
        name=f"calibrated_{family}"
        file=a.new/f"bank/{name}_1024/h2_{name}_1024.fits"
        energies=fits.getdata(file,1).field(0)
        intens=car_strip(sky_cube(a.new,name),longitude,latitude)
        values.append(integral_piecewise(energies,intens,10000,31622.7766017))
    sets=[(values,extent(longitude,latitude))]
    for selection in ("PSF0","PSF3"):
        v=[sum(fits.getdata(a.new/f"fold_{selection}/{gas}_calibrated_{m}_1024/prediction.fits")[4:8].sum(axis=0)
               for gas in ("hi","h2")) for m in ("base","radial")]
        with fits.open(a.new/f"selections/{selection}/counts.fits") as f:
            sets.append((v,bounds(f[0])))
    for key,((base,radial),area),title in zip(("sky","p0","p3"),sets,
            ("Intrinsic intensity, true 10–31.6 GeV","PSF0, reconstructed 10–31.6 GeV",
             "PSF3, reconstructed 10–31.6 GeV")):
        ax=axs[key]
        im=map_panel(ax,(radial-base)/(radial+base),area,cmap=DIVERGE,
                     norm=TwoSlopeNorm(0,-.4,.4),axis=False)
        ax.set_title(title); ax.set_yticks([-8,0,8]); ax.tick_params(labelleft=True,labelbottom=key=="p3")
        ax.set_ylabel("$b$ [deg]")
        if key=="p3": ax.set_xlabel("$l$ [deg]")
    fig.colorbar(im,ax=[axs[k] for k in ("sky","p0","p3")],label=r"$(r-c)/(r+c)$",shrink=.87)
    return fig


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path)
    p.add_argument("--wcda",type=Path)
    p.add_argument("--early",type=Path,default=ROOT/"results/final/profiles/early")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--only",type=int,nargs="+",choices=range(1,10),default=list(range(1,10)))
    args=p.parse_args()
    cache=args.cache
    args.root=ROOT; args.current=ROOT/"results/cycle4"; args.graphs=ROOT/"results/cycle2/graphs"
    if cache:
        args.new, args.previous, args.old=(cache/f"cycle{k}" for k in (4,3,2))
    from plot_release_diagnostics import figures
    recipes=[(atlas,"atlas"),(transport,"transport"),(profile,"profile"),(response,"response"),*figures()]
    for num in args.only:
        if num == 9:
            save(atlas(args, full=True), args.out, "s02_lat_atlas")
        else:
            function, label = recipes[num-1]
            save(function(args), args.out, f"fig{num:02d}_{label}")


if __name__=="__main__":
    main()
