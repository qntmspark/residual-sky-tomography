"""Project and compare the controlled foregrounds on the two-year LAT response."""
import argparse
from itertools import product
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fermi_cycle2_fit import open_inputs
from fermi_cycle2_models import diffuse,geometry,library,project,write_cube
from residual_sky.cycle3_stats import PoissonDesign
from residual_sky.identifiability import nuisance_basis,perpendicular


def model_inventory():
    result={}
    for population,transport in product(("released","original"),("base","radial")):
        name=f"{population}_{transport}"
        for tag,profile,channel in (("hi","constant","hadronic_hi"),
                                    ("h2_const","constant","hadronic_h2"),
                                    ("h2_radco","radialco","hadronic_h2")):
            result[f"{name}_{tag}"]=(f"{name}_{profile}",channel,.5)
    for nside in (64,128,256):
        folder=f"molecular_nside{nside}"+("_full" if nside==256 else "")
        result[f"resolution_{nside}"]=(folder,"hadronic_h2",.25)
    for nside in (512,1024):
        result[f"resolution_{nside}"]=(f"molecular_nside{nside}_full","hadronic_h2",.25)
    for nside in (512,1024):
        result[f"resolution_{nside}_area8"]=(f"molecular_nside{nside}_full","hadronic_h2",.25)
    result["resolution_1024_area4"]=("molecular_nside1024_full","hadronic_h2",.25)
    result["resolution_radial128"]=("molecular_radial128","hadronic_h2",.25)
    for family in ("base","radial"):
        tag=f"calibrated_{family}"
        result[f"{tag}_hi"]=(tag,"hadronic_hi",.5)
        result[f"{tag}_h2"]=(tag,"hadronic_h2",.5)
    return result


def average_cylindrical_pixels(hdus,nside,ll,bb,area,samples):
    """Average input pixel intensities on an equal-solid-angle CAR subgrid."""
    size=abs(ll[0,1]-ll[0,0])
    grid=HEALPix(nside=nside,order="ring")
    north=np.sin(np.deg2rad(bb[:,0]+size/2))
    south=np.sin(np.deg2rad(bb[:,0]-size/2))
    offsets=(np.arange(samples)+.5)/samples
    longitude=[((ll[0]+(i-.5)*size)%360)[None,:]*u.deg for i in offsets]
    latitude=[np.arcsin(south+i*(north-south))[:,None]*u.rad for i in offsets]
    pixels=[grid.lonlat_to_healpix(lon,lat).astype(np.int32) for lat in latitude for lon in longitude]
    energies, output, flux_error=[],[],[]
    for layer in hdus[1:]:
        header=layer.header
        energy=(header["ENERGY"]*u.J).to_value(u.MeV)
        if energy>2e6:
            break
        assert (header["NSIDE"],header["ORDERING"],header["COORDSYS"],header["TUNIT1"])==(
            nside,"RING","G","GeV^-1 m^-2 s^-1 sr^-1")
        intensity=np.asarray(layer.data["TFLOAT"])
        if np.any(~np.isfinite(intensity) | (intensity<0)):
            raise ValueError("Invalid native sky intensity")
        mean=np.zeros(ll.shape)
        for mapping in pixels:
            mean+=intensity[mapping]
        mean*=1e-7/len(pixels)
        integrated=intensity.sum(dtype=float)*4*np.pi/len(intensity)*1e-7
        flux_error.append(float(np.sum(mean*area)/integrated-1) if integrated>0 else 0.)
        energies.append(energy)
        output.append(mean)
    return np.array(energies),np.array(output),flux_error


OPTIONAL_RESOLUTIONS=("resolution_512","resolution_1024","resolution_512_area8",
                      "resolution_1024_area8","resolution_1024_area4")


def projection(emission,out,groups):
    models=model_inventory()
    out.mkdir(parents=True,exist_ok=True)
    changes={}
    default=[name for name in models if not name.startswith("calibrated_") and name not in OPTIONAL_RESOLUTIONS]
    for name in groups or default:
        model,channel,pixel=models[name]
        file=emission/model/f"{channel}_energy_cube.fits"
        ll,bb,area,head=geometry(pixel)
        with fits.open(file) as h:
            nside=h[1].header["NSIDE"]
            subpixels=int(name.rsplit("area",1)[1]) if "_area" in name else 0
            energies,grid,err=(average_cylindrical_pixels(h,nside,ll,bb,area,subpixels)
                               if subpixels else project(h,nside,ll,bb,area))
        path=(out/f"{name}.fits").resolve()
        write_cube(path,grid,energies,head)
        library([diffuse(name,path)],out/f"{name}.xml")
        changes[name]={"input":file.name,"emission_case":model,"car_pixel_degrees":pixel,"equal_area_quadrature_per_axis":subpixels,
                       "max_fractional_intensity_projection_difference":float(np.max(np.abs(err)))}
        print(name,changes[name]["max_fractional_intensity_projection_difference"],flush=True)
    report=out/(f"projection_{groups[0]}.json" if groups else "projection.json")
    report.write_text(json.dumps(changes,indent=2)+"\n")


def load_counts(fold,tag,shape):
    with fits.open(fold/tag/"prediction.fits") as h:
        a=h[0].data.astype(float)
    if a.shape!=shape or a.min()<0 or a.max()<=0:
        raise ValueError(f"Invalid folded count cube for {tag}")
    return a


def fit_masked(n,design,mask):
    out=PoissonDesign(design[mask]).fit(n[mask])
    return {"deviance":out.deviance,"scales":out.scale.tolist(),"kkt_error":out.kkt_error}


def fit_bank(a):
    n,released_base,names,*_=open_inputs(a.observation,a.released,"base_min")
    _,released_radial,*_=open_inputs(a.observation,a.released,"gamma_optimized_min")
    _,original_base,*_=open_inputs(a.observation,a.original,"trial_base")
    _,original_radial,*_=open_inputs(a.observation,a.original,"trial_radial")
    mask=fits.getdata(a.mask,"SOURCE_KEEP").astype(bool)
    full=np.ones_like(n,dtype=bool)
    subset=np.broadcast_to(mask,n.shape)
    alternate={("released","base"):released_base,("released","radial"):released_radial,
               ("original","base"):original_base,("original","radial"):original_radial}
    common=[released_base[...,i] for i in range(4,8)]
    components={name:load_counts(a.fold,name,n.shape) for name in model_inventory()
                if ((not name.startswith("calibrated_") and name not in OPTIONAL_RESOLUTIONS)
                    or (a.fold/name/"prediction.fits").exists())}
    results={}
    deltas={}
    for origin,co,leptons in product(("released","original"),("const","radco"),("common","matched")):
        prefix=f"{origin}_{co}_{leptons}"
        candidate={}
        for transport in ("base","radial"):
            key=f"{origin}_{transport}"
            a_h1=components[f"{key}_hi"]
            a_h2=components[f"{key}_h2_{co}"]
            parent=alternate[(origin,transport)] if leptons=="matched" else released_base
            design=np.stack([a_h1,a_h2,parent[...,2],parent[...,3],*common],axis=-1)
            candidate[transport]=design
            results[f"{prefix}_{transport}"]={"full":fit_masked(n,design,full),
                                              "masked":fit_masked(n,design,subset)}
        delta={s:results[f"{prefix}_radial"][s]["deviance"]-results[f"{prefix}_base"][s]["deviance"]
               for s in ("full","masked")}
        base_model=candidate["base"]
        scale=results[f"{prefix}_base"]["full"]["scales"]
        weight=np.sqrt((base_model@scale).ravel())
        raw=base_model.reshape(-1,len(scale))/weight[:,None]
        contrast=(candidate["radial"][...,:2]-base_model[...,:2])@scale[:2]
        contrast=contrast.ravel()/weight
        res=perpendicular(contrast,nuisance_basis(raw))
        singular=np.linalg.svd(raw/np.linalg.norm(raw,axis=0),compute_uv=False)
        delta["differential_fisher_fraction"]=float((res@res)/(contrast@contrast))
        delta["normalized_derivative_singular_values"]=singular.tolist()
        deltas[prefix]=delta

    resolution={}
    for i in (64,128,256):
        original_hi=components["original_base_hi"]
        design=np.stack([original_hi,components[f"resolution_{i}"],released_base[...,2],
                         released_base[...,3],*common],axis=-1)
        reference=components["resolution_256"]
        d=components[f"resolution_{i}"]-reference
        resolution[str(i)]={"full":fit_masked(n,design,full),"masked":fit_masked(n,design,subset),
                            "relative_count_l1_vs_256":float(np.abs(d).sum()/reference.sum()),
                            "energy_band_fractional_count_shifts_vs_256":
                                (d.reshape(4,4,-1).sum(axis=(1,2))/reference.reshape(4,4,-1).sum(axis=(1,2))).tolist()}
    finest_pair=None
    if "resolution_512" in components:
        f=components["resolution_512"]
        ref=components["resolution_256"]
        diff=f-ref
        design=np.stack([components["original_base_hi"],f,released_base[...,2],released_base[...,3],*common],axis=-1)
        finest_pair={"folded_count_l1_256_relative_to_512":float(abs(diff).sum()/f.sum()),
                     "energy_band_relative_total_differences":
                         (diff.reshape(4,4,-1).sum(axis=(1,2))/f.reshape(4,4,-1).sum(axis=(1,2))).tolist(),
                     "nside512_full":fit_masked(n,design,full),"nside512_masked":fit_masked(n,design,subset)}
    highest_pair=None
    if "resolution_1024" in components:
        f=components["resolution_1024"]
        ref=components["resolution_512"]
        diff=ref-f
        design=np.stack([components["original_base_hi"],f,released_base[...,2],released_base[...,3],*common],axis=-1)
        highest_pair={"folded_count_l1_512_relative_to_1024":float(abs(diff).sum()/f.sum()),
                      "energy_band_relative_total_differences":
                          (diff.reshape(4,4,-1).sum(axis=(1,2))/f.reshape(4,4,-1).sum(axis=(1,2))).tolist(),
                      "nside1024_full":fit_masked(n,design,full),"nside1024_masked":fit_masked(n,design,subset)}
    area_checks={}
    for label,coarse,fine in (
        ("512_to_1024_area8","resolution_512_area8","resolution_1024_area8"),
        ("1024_area4_to_area8","resolution_1024_area4","resolution_1024_area8"),
        ("1024_centre_to_area8","resolution_1024","resolution_1024_area8"),
    ):
        if coarse not in components or fine not in components:
            continue
        older,ref=components[coarse],components[fine]
        diff=older-ref
        area_checks[label]={"folded_count_relative_l1":float(np.abs(diff).sum()/ref.sum()),
                            "band_relative_shifts":(diff.reshape(4,4,-1).sum(axis=(1,2))/
                                ref.reshape(4,4,-1).sum(axis=(1,2))).tolist()}
    for nside in (512,1024):
        key=f"resolution_{nside}_area8"
        if key not in components:
            continue
        design=np.stack([components["original_base_hi"],components[key],
                         released_base[...,2],released_base[...,3],*common],axis=-1)
        area_checks[f"{nside}_area8_fit"]={"full":fit_masked(n,design,full),"masked":fit_masked(n,design,subset)}
    interaction={}
    for lepton in ("common","matched"):
        gamma=deltas[f"released_radco_{lepton}"]["full"]-deltas[f"released_const_{lepton}"]["full"]
        other=deltas[f"original_radco_{lepton}"]["full"]-deltas[f"original_const_{lepton}"]["full"]
        interaction[lepton]={"released_cr_effect_on_transport_contrast":gamma,
                             "original_cr_effect_on_transport_contrast":other,
                             "grid_source_by_co_interaction":other-gamma}
    foreground_profiles={}
    for origin in ("released","original"):
        tests={}
        for transport in ("base","radial"):
            tag=f"{origin}_{transport}"
            cols=[components[f"{tag}_hi"],components[f"{tag}_h2_const"],components[f"{tag}_h2_radco"],
                  released_base[...,2],released_base[...,3],*common]
            design=np.stack(cols,axis=-1)
            tests[transport]={"full":fit_masked(n,design,full),"masked":fit_masked(n,design,subset)}
        foreground_profiles[origin]={"results":tests,
            "delta_deviance_radial_minus_base":{mask:tests["radial"][mask]["deviance"]-
                                               tests["base"][mask]["deviance"] for mask in ("full","masked")}}
    extra={}
    for label, pairs in (
        ("aligned_nside128",(("original_base_hi","resolution_128"),("original_radial_hi","resolution_radial128"))),
        ("calibrated",(("calibrated_base_hi","calibrated_base_h2"),("calibrated_radial_hi","calibrated_radial_h2"))),
    ):
        if not all(name in components for pair in pairs for name in pair):
            continue
        tests={}
        for name,pair in zip(("base","radial"),pairs):
            design=np.stack([*(components[k] for k in pair),released_base[...,2],released_base[...,3],*common],axis=-1)
            tests[name]={"full":fit_masked(n,design,full),"masked":fit_masked(n,design,subset)}
        extra[label]={"results":tests,"delta_deviance_radial_minus_base":{
            mask:tests["radial"][mask]["deviance"]-tests["base"][mask]["deviance"] for mask in ("full","masked")}}
    out={
        "component_order":names,"source_mask_reference":a.mask.name,
        "observed_events":int(n.sum()),"factorial_design":{
            "cosmic_ray_grid_provenance":["released","original"],"transport":["base","radial"],
            "carbon_monoxide_conversion":["constant","published radial"],
            "leptonic_design":["shared released Base","family-specific"]},
        "results":results,"paired_transport_delta_deviance":deltas,"CO_interaction":interaction,
        "nonnegative_CO_shape_mixture_profiles":foreground_profiles,"additional_transport_pairs":extra,
        "molecular_resolution":resolution,
        "extended_molecular_resolution_check":finest_pair,
        "highest_molecular_resolution_check":highest_pair,
        "area_averaged_car_projection_checks":area_checks,
        "resolution_prespecified_tolerance":{"relative_folded_component_count_l1":.02,
                                             "relative_band_total_error":.02},
        "scope":"All runs share actual LAT exposure and grouped 4FGL point and extended populations. "
                "The regenerated hadronic factorial holds radiation implementation and native resolution fixed. "
                "Nonnested deviance estimates describe these designs and have no direct significance calibration.",
    }
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"foreground_attribution.json").write_text(json.dumps(out,indent=2)+"\n")
    fig,axs=plt.subplots(1,2,figsize=(10.5,4.5),layout="constrained")
    labels=list(deltas)
    for offset,selection,color in ((-.15,"full","#345876"),(.15,"masked","#a45d40")):
        axs[0].barh(np.arange(len(labels))+offset,[deltas[k][selection] for k in labels],
                    height=.27,label=selection,color=color)
    axs[0].set(yticks=np.arange(len(labels)),yticklabels=[x.replace("_"," ") for x in labels],
               xlabel="Radial minus conventional Poisson deviance")
    axs[0].axvline(0,color="black",linewidth=.65)
    axs[0].legend(frameon=False)
    pairs=["64 / 256","128 / 256"]
    distances=[resolution[x]["relative_count_l1_vs_256"] for x in ("64","128")]
    if finest_pair:
        pairs.append("256 / 512")
        distances.append(finest_pair["folded_count_l1_256_relative_to_512"])
    if highest_pair:
        pairs.append("512 / 1024")
        distances.append(highest_pair["folded_count_l1_512_relative_to_1024"])
    if "512_to_1024_area8" in area_checks:
        pairs.append("512 / 1024\narea average")
        distances.append(area_checks["512_to_1024_area8"]["folded_count_relative_l1"])
    axs[1].plot(pairs,np.asarray(distances)*100,"s-",color="#467567")
    axs[1].axhline(2,color="#865442",linestyle="--",linewidth=.8,label="Prespecified tolerance")
    axs[1].set(xlabel="Native HEALPix NSIDE pair",ylabel="Folded molecular count difference [%]")
    axs[1].legend(frameon=False)
    fig.savefig(a.out/"foreground_attribution.pdf")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    commands=p.add_subparsers(dest="command",required=True)
    proj=commands.add_parser("project")
    proj.add_argument("--emission",required=True,type=Path)
    proj.add_argument("--out",required=True,type=Path)
    proj.add_argument("--groups",nargs="+",choices=model_inventory())
    fit=commands.add_parser("fit")
    for label in ("observation","released","original","fold","mask","out"):
        fit.add_argument(f"--{label}",required=True,type=Path)
    a=p.parse_args()
    if a.command=="project":
        projection(a.emission,a.out,a.groups)
    else:
        fit_bank(a)


if __name__=="__main__":
    main()
