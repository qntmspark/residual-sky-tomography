"""Compact astronomical diagnostics and survey comparisons for the release."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
from graph_cycle3_epochs import epoch_fit
from graph_cycle3_refit import graph_bank, grouping
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
from plot_final_diagnostics import discrepancy_figure, masks
from plot_final_figures import BLUE, DARK, RED, car_strip, extent, map_panel, panel, signed, sky_cube
from scipy.sparse import load_npz, triu

from plot_release_figures import DIVERGE, mollweide, read, save
from residual_sky.graph_methods import spectral_filters


def graph(a):
    with np.load(a.graphs/"graph_covariates.npz") as f:
        cov=dict(f)
    lon,lat=cov["lon"],cov["lat"]
    positions=np.column_stack((lon,lat))
    limits=extent(lon.reshape(24,180)[0],lat.reshape(24,180)[:,0])
    fig,axes=plt.subplots(3,2,figsize=(7.05,4.55),height_ratios=(1.6,1,1),layout="constrained")
    region=(lon>14)&(lon<27)&(lat>-3)&(lat<6)
    for i,(key,op,title) in enumerate((("hi","angular","Angular edges over H I"),
              ("co","joint_gas","Joint gas edges over CO"))):
        ax=axes[0,i]
        raw=cov[key].reshape(24,180)
        values=np.log10(raw) if key=="hi" else np.arcsinh(raw/2)
        shown=values.ravel()[region]
        plot=map_panel(ax,values,limits,cmap="cividis",norm=plt.Normalize(*np.quantile(shown,[.03,.97])),
                       axis=False)
        edges=triu(load_npz(a.graphs/f"graph_{op}.npz"),k=1,format="coo")
        selected=region[edges.row]&region[edges.col]
        weights=-edges.data[selected]
        species=positions[np.column_stack((edges.row[selected],edges.col[selected]))]
        strong=weights>=np.quantile(weights,.68)
        ax.add_collection(LineCollection(species[strong], colors="white",
                          lw=.24+.82*weights[strong]/weights.max(),alpha=.69))
        ax.set(xlim=(27,14),ylim=(-3,6),xticks=[15,20,25],yticks=[-2,2,5],
               xlabel="$l$ [deg]",ylabel="$b$ [deg]")
        ax.tick_params(labelbottom=True,labelleft=True)
        panel(ax,"ab"[i],title)
        fig.colorbar(plot,ax=ax,shrink=.8,pad=.02,label=r"$\log_{10} N_{\rm HI}$ [cm$^{-2}$]" if i==0 else r"asinh($W_{\rm CO}/2$)")
    epochs=[epoch_fit(a.new/f"results/production/{split}/calibrated_base_full.fits")
            for split in ("early","late")]
    keep=epochs[0][-2]
    np.testing.assert_array_equal(keep,epochs[1][-2])
    x,y=[(grouping(n-mu)/ref)[0] for _,_,n,mu,ref,_,_ in epochs]
    names, bank=graph_bank(a.graphs,{"retained":keep})
    lap=bank["retained"][names.index("joint_gas")]
    local=.5*(x*(lap@y)+y*(lap@x))
    known=read(a.current/"fine_cross_epoch/cross_epoch_graphs.json")["models"]["calibrated_base"]
    np.testing.assert_allclose(local.sum(),known["observed_cross_power"][2][0],atol=1e-8)
    _,mid=spectral_filters(lap,(x+y)/2)
    for i,(value,name,norm) in enumerate(((x,"Early residual",TwoSlopeNorm(0,-4.5,4.5)),
        (y,"Late residual",TwoSlopeNorm(0,-4.5,4.5)),(local,"Local gas-graph cross-power",signed(local,98.5)),
        (mid,"Intermediate-scale residual",signed(mid,98.5)))):
        ax=axes[1+i//2,i%2]; full=np.full(keep.size,np.nan); full[keep]=value
        im=map_panel(ax,full.reshape(24,180),limits,cmap=DIVERGE,norm=norm,axis=False)
        ax.set_xticks([-60,0,60]); ax.set_yticks([-8,0,8])
        ax.tick_params(labelbottom=i>=2,labelleft=i%2==0)
        if i%2==0: ax.set_ylabel("$b$ [deg]")
        if i>=2: ax.set_xlabel("$l$ [deg]")
        panel(ax,"cdef"[i],name)
        for meridian in (-60, 0, 60):
            ax.axvline(meridian, color="#536780", ls=":", lw=.5, alpha=.37)
        ax.axhline(0, color="#536780", ls=":", lw=.5, alpha=.37)
        if i == 1:
            fig.colorbar(im, ax=axes[1], orientation="horizontal", pad=.065, shrink=.46,
                         label="Standardized residual")
        elif i > 1:
            fig.colorbar(im, ax=ax, pad=.015, shrink=.85)
    return fig


def add_apertures(ax,a):
    instruments={"WCDA":(a.wcda,"anc/Mask.txt"),"KM2A":(a.previous/"lhaaso/km2a-source-v2.tar.gz","anc/mask.txt")}
    lon,lat=np.arange(12.125,238,.25),np.arange(-6.875,7,.25)
    field=car_strip(sky_cube(a.new,"calibrated_radial")[4],lon,lat)
    im=map_panel(ax,field,extent(lon,lat),cmap="cividis",reverse=False,
                 norm=LogNorm(*np.quantile(field[field>0],[.01,.997])))
    for (name,pair),color,style in zip(instruments.items(),("#82f0df","#ffe18e"),("-","--")):
        source,radii=masks(*pair)
        for c,r in zip(source,radii):
            if 7 < c.l.deg < 243:
                edge=c.directional_offset_by(np.arange(361)*u.deg,r*u.deg)
                ax.plot(edge.l.deg,edge.b.deg,style,lw=.55,color=color)
        ax.plot([],[],style,lw=1.25,color=color,label=f"{name} exclusions")
    ax.vlines([15,125,235],-5,5,color="white",lw=.7)
    ax.hlines([-5,5],15,235,color="white",lw=.7)
    ax.text(60,5.8,"Inner",color="white"); ax.text(174,5.8,"Outer",color="white")
    ax.set(xlim=(12,238),ylim=(-7,7),yticks=(-5,0,5))
    ax.legend(ncols=2,loc="lower center",facecolor=DARK,labelcolor="white",framealpha=.91)
    return im


def photons(a):
    matched=read(a.current/"matched/matched_photons.json")["geometric_coverage_and_profiles"]
    tev=read(a.current/"tev_ensemble/tev_nuclear_scenarios.json")
    population=read(a.root/"results/cycle3/populations/population_consistency.json")
    fig=plt.figure(figsize=(7.05,5.05),layout="constrained")
    spec=fig.add_gridspec(3,2,height_ratios=(.92,2.3,1))
    ax=fig.add_subplot(spec[0,:])
    im=add_apertures(ax,a)
    fig.colorbar(im,ax=ax,pad=.02,label=r"$I_\gamma$")
    panel(ax,"a","GeV foreground with published TeV exclusions")
    for j,which in enumerate(("inner","outer")):
        upper=fig.add_subplot(spec[1,j]); lower=fig.add_subplot(spec[2,j],sharex=upper)
        for instrument,marker,style in (("WCDA","o","-"),("KM2A","s","--")):
            points=tev["observed"][instrument][which]
            e=np.asarray(points["mean_energy_TeV"]); flux=np.asarray(points["flux"])
            error=np.array([points["stat_error_lower"],points["stat_error_upper"]])
            uncertainty=np.hypot(error,points["systematic_error"])
            upper.errorbar(e,e**2*flux,e**2*uncertainty,fmt=marker,ms=3,lw=.65,color="#4a5261",
                           mfc=DARK if instrument=="WCDA" else "white",label=instrument)
            for member,key,color in (("conventional","base",BLUE),("radial","radial",RED)):
                row=matched[which][instrument]["0.8"]["models"][f"calibrated_{key}"]
                norm=row["LAT"]["normalization"]
                model=tev["models"][member]["survey"][instrument]["regions"][which]
                energy=np.array(model["energy_TeV"]); values=np.array(model["hadronic_intensity_per_TeV_cm2_s_sr"])
                positions=np.searchsorted(e,energy)
                np.testing.assert_allclose(e[positions],energy)
                trial=np.array([val["survey"][instrument]["regions"][which]["hadronic_intensity_per_TeV_cm2_s_sr"]
                          for name,val in tev["models"].items() if name.startswith(member+"_soft_")])
                upper.plot(energy,energy**2*values,color=color,ls=style,lw=1.05)
                upper.plot(energy,energy**2*values*norm,color=color,ls=style,lw=.8,alpha=.62)
                upper.fill_between(energy,energy**2*trial.min(axis=0)*norm,
                                   energy**2*trial.max(axis=0)*norm,color=color,alpha=.19,lw=0)
                u0=row["GeV_intensity_at_unit_scale"]; x=np.array(u0["energy_TeV"])
                upper.plot(x,x**2*norm*np.asarray(u0["total_hadronic_per_TeV_cm2_s_sr"]),
                           ls=style,lw=1,color=color)
                if key=="base":
                    lower.errorbar(energy,(flux[positions]-values)/values,
                       uncertainty[:,positions]/values,fmt=marker,color=DARK,ms=2.9,lw=.65,
                       mfc=DARK if instrument=="WCDA" else "white")
                    if j==0 and instrument=="WCDA":
                        np.testing.assert_allclose(population["wcda_energy_TeV"],energy)
                        extra=sum(np.asarray(v[1]) for v in population["wcda_inner_differential_intensity_quantiles"].values())
                        upper.plot(energy,energy**2*(norm*values+extra),color="#6b489d",lw=1,
                                   ls="-.",label="+ unresolved example")
        upper.plot([],[],color=BLUE,label="Conventional"); upper.plot([],[],color=RED,label="Radial")
        upper.set(xscale="log",yscale="log",xlim=(.002,1000))
        upper.tick_params(labelbottom=False)
        if not j: upper.set_ylabel(r"$E^2 I_\gamma$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
        upper.legend(frameon=False,ncols=2,fontsize=6,loc="lower left")
        panel(upper,"bc"[j],f"{which.capitalize()} Galactic sector")
        lower.axhline(0,color="#687585",lw=.65)
        lower.set(xscale="log",xlabel="Photon energy [TeV]")
        if not j: lower.set_ylabel(r"$(I_{\rm obs}-I_c)/I_c$")
    return fig


def tracks(a):
    fig=plt.figure(figsize=(7.05,4.5),layout="constrained")
    g=fig.add_gridspec(2,2)
    ax=fig.add_subplot(g[0,0],projection="mollweide")
    hp=HEALPix(nside=32,order="ring",frame="galactic")
    folder=a.new/"emission_muon_radial"
    with (fits.open(folder/"neutrino_hi_energy_cube.fits") as hi,
          fits.open(folder/"neutrino_h2_energy_cube.fits") as h2):
        en=(np.array([row.header["ENERGY"] for row in hi[1:]])*u.J).to_value(u.TeV)
        idx=np.argmin(abs(en-10))+1
        row=(hi[idx].data.field(0)+h2[idx].data.field(0))*.1*en[idx-1]**2
    lon,lat=np.arange(-179.5,180),np.arange(-89.5,90)
    index=hp.lonlat_to_healpix((lon%360)[None,:]*u.deg,lat[:,None]*u.deg)
    image=row[index]
    im=mollweide(ax,image,lon,lat,LogNorm(*np.quantile(image[image>0],[.02,.997])))
    panel(ax,"a",r"True Earth $\nu_\mu+\bar\nu_\mu$, 10 TeV")
    fig.colorbar(im,ax=ax,pad=.032,shrink=.78,label=r"$E^2I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    ax=fig.add_subplot(g[0,1])
    elo,ehi,dlo,dhi,area=np.loadtxt(a.previous/"public_tracks/dr2/irfs/IC86_effectiveArea.csv").T
    dec,en=np.unique(np.r_[dlo,dhi]),np.unique(np.r_[elo,ehi])
    canvas=np.full((len(en)-1,len(dec)-1),np.nan)
    canvas[np.searchsorted(en,elo),np.searchsorted(dec,dlo)]=area
    im=ax.pcolormesh(dec,10**(en-3),np.ma.masked_less_equal(canvas,0),
                 cmap="viridis",norm=LogNorm(*np.quantile(area[area>0],[.012,.99])),rasterized=True)
    ax.set(yscale="log",ylabel="True energy [TeV]",xlabel="True declination [deg]")
    panel(ax,"b","IceTracks IC86 effective area")
    fig.colorbar(im,ax=ax,pad=.02,shrink=.78,label=r"$A_{\rm eff}$ [cm$^2$]")
    with np.load(a.current/"tracks/response_82034/flavored_response.npz") as data:
        rows=[(data[f"{m}_hi"]+data[f"{m}_h2"]).sum(axis=(0,1,3,4))
              for m in ("conventional","radial")]
    dec=np.rad2deg(np.arcsin(np.linspace(-1,1,25))); ra=np.linspace(0,360,73)
    for i,(field,title) in enumerate(((rows[-1],"Radial reconstructed event field"),
                                      (rows[1]/rows[1].sum()-rows[0]/rows[0].sum(),"RA-uniform mode removed"))):
        ax=fig.add_subplot(g[1,i])
        if i==1:
            field=field-field.mean(axis=1,keepdims=True)
            np.testing.assert_allclose(field.sum(axis=1),0,atol=1e-17)
        im=ax.pcolormesh(ra,dec,field,rasterized=True,cmap=DIVERGE if i else "cividis",
             norm=signed(field,99.5) if i else LogNorm(*np.percentile(field[field>0],[2,99.8])))
        ax.set(xlabel="Reconstructed RA [deg]",ylabel="Reconstructed dec. [deg]",xticks=[0,90,180,270,360])
        panel(ax,"cd"[i],title)
        fig.colorbar(im,ax=ax,pad=.02,label="Probability difference per cell" if i else "Unit-amplitude tracks per cell")
    return fig


def worlds(a):
    fig=discrepancy_figure(a)
    ax=next(x for x in fig.axes if "Refitted count worlds" in x.get_title(loc="left"))
    handles,labels=ax.get_legend_handles_labels()
    ax.legend(handles,labels,loc="upper right",ncols=2,frameon=False,borderaxespad=.48)
    return fig


def figures():
    return [(graph,"graphs"),(photons,"photons"),(tracks,"tracks"),(worlds,"worlds")]
