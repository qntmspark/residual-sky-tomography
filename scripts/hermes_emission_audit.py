"""Compare executed HERMES emission with the archived sky products."""
import argparse
import hashlib
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from fermi_cycle2_models import geometry, project


GROUPS = {
    "hadronic_hi": ("hadronic_hi",),
    "hadronic_h2": ("hadronic_h2",),
    "inverse_compton": ("inverse_compton_cmb", "inverse_compton_isrf"),
    "bremsstrahlung": ("brems_hi", "brems_h2"),
}
FAMILIES = {"trial_base": "base_min", "trial_radial": "gamma_optimized_min"}


def planes(folder, channel, targets):
    with fits.open(folder/f"{channel}_energy_cube.fits") as h:
        axis=(np.array([row.header["ENERGY"] for row in h[1:]])*u.J).to_value(u.GeV)
        indices=[int(np.argmin(np.abs(np.log(axis/t)))) for t in targets]
        if not np.allclose(axis[indices],targets,rtol=2e-6):
            raise ValueError(f"Missing energies in {folder}/{channel}")
        return h[1].header["NSIDE"],np.stack([h[i+1].data.field(0) for i in indices]).astype(float)


def stack_total(folder, names, output, note):
    with fits.open(folder/f"{names[0]}_energy_cube.fits") as first:
        total=fits.HDUList([h.copy() for h in first])
    for name in names[1:]:
        with fits.open(folder/f"{name}_energy_cube.fits") as other:
            if len(other)!=len(total):
                raise ValueError(f"Inconsistent energy axis in {folder}/{name}")
            for a,b in zip(total[1:],other[1:]):
                for key in ("ENERGY","NSIDE","ORDERING","COORDSYS","TUNIT1"):
                    if a.header[key]!=b.header[key]:
                        raise ValueError(f"Inconsistent {key} in {folder}/{name}")
                a.data.field(0)[:]+=b.data.field(0)
    total[0].header["CHANNEL"]=note
    total[0].header["HISTORY"]="Summed physical intensity over " + ", ".join(names)
    total.writeto(output,checksum=True,overwrite=True)
    with output.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def released(source, energy):
    axis, values=source[1].data.field(0)/1e3, source[0].data
    hi=min(max(np.searchsorted(axis,energy),1),len(axis)-1)
    lo=hi-1
    frac=np.log(energy/axis[lo])/np.log(axis[hi]/axis[lo])
    a,b=values[lo].astype(float),values[hi].astype(float)
    floor=1e-80
    new=np.exp((1-frac)*np.log(np.maximum(a,floor))+frac*np.log(np.maximum(b,floor)))
    return np.where((a>0)&(b>0),new,(1-frac)*a+frac*b)


def metrics(new, ref, area, mask):
    w=np.broadcast_to(area,mask.shape)[mask]
    a,b=new[mask],ref[mask]
    return {"physical_integrated_new_to_reference":float((w@a)/(w@b)),
            "intensity_weighted_relative_l1":float((w@np.abs(a-b))/(w@b)),
            "unit_integral_shape_l1":float(w@np.abs(a/(w@a)-b/(w@b)))}


def healpix_display(nside, values, ll, bb):
    grid=HEALPix(nside=nside,order="ring")
    return values[grid.lonlat_to_healpix((ll%360)*u.deg,bb*u.deg)]


def audit(emission, reference, out):
    out.mkdir(parents=True,exist_ok=True)
    ll,bb,area,_=geometry(.5)
    mask=(abs(ll)<90)&(abs(bb)<12)
    along=(abs(bb[:,0])<3)
    inside=(abs(ll[0])<60)
    energies=[10.,100.]
    payload={"gamma_component_comparison":{},"high_energy_models":{},"map_convergence":{},
             "interaction_and_attenuation_checks":{}}
    fig,axes=plt.subplots(2,2,figsize=(10,5),layout="constrained")
    gamma_store={}
    for row,(local,archive) in enumerate(FAMILIES.items()):
        folder=emission/local
        nside=json.loads((folder/"emission_summary.json").read_text())["nside"]
        result={}
        original, archived=[],[]
        for group,names in GROUPS.items():
            maps=[]
            for name in names:
                with fits.open(folder/f"{name}_energy_cube.fits") as h:
                    e,m,_=project(h,nside,ll,bb,area)
                    maps.append(m[[np.argmin(abs(e/1000-t)) for t in energies]])
            combined=sum(maps)
            with fits.open(reference/f"{archive}_{group}.fits",memmap=True) as h:
                old=np.stack([released(h,t) for t in energies])
            result[group]={str(t):metrics(a,b,area,mask) for t,a,b in zip(energies,combined,old)}
            release_id="BASE" if row==0 else "RADIAL"
            radiation_test=emission/f"released_grid_{release_id}"/f"{group}_energy_cube.fits"
            if group.startswith("hadronic") and radiation_test.exists():
                with fits.open(radiation_test) as h:
                    _,retraced,_=project(h,h[1].header["NSIDE"],ll,bb,area)
                result[group]["rerendering_released_density"]={
                    str(t):metrics(a,b,area,mask) for t,a,b in zip(energies,retraced,old)
                }
            if group=="hadronic_h2":
                for tag, folder_xco in (("published_xco_with_released_density",f"released_grid_{release_id}_xco"),
                                        ("published_xco_with_new_density",f"{local}_xco")):
                    experiment=emission/folder_xco/f"{group}_energy_cube.fits"
                    if experiment.exists():
                        with fits.open(experiment) as h:
                            en,changed,_=project(h,h[1].header["NSIDE"],ll,bb,area)
                        at=[int(np.argmin(abs(en/1000-value))) for value in energies]
                        result[group][tag]={str(t):metrics(changed[k],b,area,mask)
                                            for t,k,b in zip(energies,at,old)}
            original.append(combined)
            archived.append(old)
        tot,ref=sum(original),sum(archived)
        gamma_store[local]=tot
        result["total"]={str(t):metrics(a,b,area,mask) for t,a,b in zip(energies,tot,ref)}
        result["total_FITS_sha256"]=stack_total(folder,tuple(n for v in GROUPS.values() for n in v),
                                                 out/f"{local}_combined_gamma.fits","total_gamma")
        for i,(energy,first,second) in enumerate(zip(energies,tot,ref)):
            style="-" if i==0 else ":"
            for ax,coords,new,old in (
                (axes[row,0],ll[0],first[along].mean(axis=0),second[along].mean(axis=0)),
                (axes[row,1],bb[:,0],first[:,inside].mean(axis=1),second[:,inside].mean(axis=1))):
                ax.plot(coords,new*energy**2*1e7,style,color="#2c6681",label=f"New {energy:g} GeV")
                ax.plot(coords,old*energy**2*1e7,style,color="#b16741",label=f"Archive {energy:g} GeV")
        axes[row,0].set(xlim=(90,-90),ylabel=r"$E^2 I$ [GeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                        title=local.replace("_"," ").capitalize()+r", $|b|<3^\circ$")
        axes[row,1].set(xlim=(-25,25),title=r"$|l|<60^\circ$")
        for ax in axes[row]:
            ax.set_yscale("log")
        payload["gamma_component_comparison"][local]=result
    axes[0,0].legend(ncols=2,fontsize=7,frameon=False)
    axes[1,0].set_xlabel("Galactic longitude [deg]")
    axes[1,1].set_xlabel("Galactic latitude [deg]")
    fig.savefig(out/"emission_profiles.pdf")
    plt.close(fig)

    e=[1000,10000,30000,100000,300000]
    catalog={}
    for case in ("base_public_input","radial_published_parameters"):
        folder=emission/f"{case}_high"
        result={}
        for particle,names in (("gamma",("hadronic_hi","hadronic_h2")),
                               ("neutrino",("neutrino_hi","neutrino_h2"))):
            nside,atomic=planes(folder,names[0],e)
            _,molecular=planes(folder,names[1],e)
            mean=(atomic+molecular).mean(axis=1)
            result[particle]={"allsky_mean_intensity":mean.tolist(),
                "total_FITS_sha256":stack_total(folder,names,out/f"{case}_high_{particle}.fits",particle)}
            catalog[(case,particle)]=(nside,atomic+molecular)
        payload["high_energy_models"][case]={"energy_GeV":e,**result}

    fig,axes=plt.subplots(2,3,figsize=(11.5,5.2),layout="constrained")
    for row,(local,case) in enumerate(zip(FAMILIES,("base_public_input","radial_published_parameters"))):
        nside = catalog[(case,"gamma")][0]
        values=[gamma_store[local][0]*1e7,
                *[healpix_display(nside,catalog[(case,p)][1][2],ll,bb) for p in ("gamma","neutrino")]]
        for col,(label,energy,img) in enumerate(zip(("Diffuse gamma rays","Hadronic gamma rays","Hadronic neutrinos"),
                                               (10,30000,30000),values)):
            ax=axes[row,col]
            image=energy**2*img
            use=(np.abs(ll)<90)&(np.abs(bb)<25)&(image>0)
            vmin,vmax=np.quantile(image[use],[.05,.98])
            obj=ax.imshow(image,extent=(180,-180,-90,90),origin="lower",cmap="magma",
                          norm=LogNorm(vmin,vmax),aspect="auto",interpolation="nearest")
            ax.set(xlim=(90,-90),ylim=(-25,25),title=f"{label}, {energy:g} GeV",
                   xticks=[60,0,-60],yticks=[-20,0,20])
            fig.colorbar(obj,ax=ax,shrink=.83,format="%.1g")
            if row: ax.set_xlabel("Galactic longitude [deg]")
            if col==0: ax.set_ylabel(("Conventional" if row==0 else "Radial diffusion")+"\nLatitude [deg]")
    fig.savefig(out/"emission_maps.pdf")
    plt.close(fig)

    tests={"production":emission/"trial_base",
           "dense_cache_los":emission/"convergence_base_32",
           "nside64":emission/"convergence_base_64"}
    for channel in ("hadronic_hi","hadronic_h2"):
        sample={}
        for test,folder in tests.items():
            path=folder/f"{channel}_energy_cube.fits"
            if path.exists():
                nside,maps=planes(folder,channel,energies)
                sample[test]=[healpix_display(nside,m,ll,bb) for m in maps]
        payload["map_convergence"][channel]={test:{
            str(t):metrics(a,b,area,mask) for t,a,b in zip(energies,vals,sample["production"])
        } for test,vals in sample.items() if test!="production"}

    checks=(
        ("attenuated_to_intrinsic_gamma","base_public_input_high","high_unattenuated","hadronic",[1e5,3e5]),
        ("proton_only_to_proton_and_helium_gamma","high_proton_only","base_public_input_high","hadronic",[1e5,3e5]),
        ("proton_only_to_proton_and_helium_neutrino","high_proton_only","base_public_input_high","neutrino",[1e5,3e5]),
        ("kamae_to_aafrag_gamma","trial_base_kamae","trial_base","hadronic",energies),
    )
    for name, first, second, channel, selected in checks:
        if all((emission/case/f"{channel}_hi_energy_cube.fits").exists() for case in (first,second)):
            values=[]
            for case in (first,second):
                ns,hi=planes(emission/case,f"{channel}_hi",selected)
                _,h2=planes(emission/case,f"{channel}_h2",selected)
                values.append((ns,hi+h2))
            (ns,a),(other,b)=values
            if ns!=other:
                raise ValueError(f"Nonmatching HEALPix grids for {name}")
            payload["interaction_and_attenuation_checks"][name]={
                "energy_GeV":selected,
                "full_sky_mean_intensity_ratio": (a.sum(axis=1)/b.sum(axis=1)).tolist(),
                "lat_region":{str(t):metrics(healpix_display(ns,x,ll,bb),
                                             healpix_display(ns,y,ll,bb),area,mask)
                              for t,x,y in zip(selected,a,b)}
            }
    (out/"emission_validation.json").write_text(json.dumps(payload,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("emission","reference","out"):
        p.add_argument(f"--{name}",required=True,type=Path)
    a=p.parse_args()
    audit(a.emission,a.reference,a.out)
