"""Profile observed transport contrasts over physically tabulated nuisance shapes."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from lat_cycle3_transport_uncertainty import PAIRS,designs
from lat_cycle4_production import supported_fit
from residual_sky.identifiability import nuisance_basis,perpendicular


def four_bands(vector):
    row=np.arange(len(vector))//(4*24*180)
    return [vector*(row==band) for band in range(4)]


def variants(nominal, alternate, lepton):
    foreground=list(np.moveaxis(nominal,1,0))
    expanded=[*foreground,lepton,*([alternate] if alternate is not None else [])]
    flexible=[*four_bands(foreground[0]),*four_bands(foreground[1]),*expanded[2:]]
    if alternate is not None:
        flexible=[*flexible[:-1],*four_bands(alternate)]
    return (("nominal",nominal),("physical_mixture",np.stack(expanded,axis=-1)),
            ("gas_and_spectral",np.stack(flexible,axis=-1)))


def nuisance_pairs(a):
    data,matrices=designs(a)
    keep=np.broadcast_to(fits.getdata(a.atlas,"SOURCE_KEEP").astype(bool),(16,24,180)).ravel()
    radial_ic=fits.getdata(a.alt_atlas,"DESIGN")[2].ravel().astype(float)
    results={}
    archive={"counts":data,"retained":keep,"radial_ic":radial_ic.astype(np.float32),
             "shared":matrices[0][:,2:].astype(np.float32)}
    for i,(family,_) in enumerate(PAIRS.items()):
        alternatives={}
        original={"released":"released","uncalibrated":"original"}.get(family)
        for j,label in enumerate(("base","radial")):
            key=f"{family}_{label}"
            archive[key]=matrices[2*i+j][:,:2].astype(np.float32)
            if original:
                file=a.fold/f"{original}_{label}_h2_const/prediction.fits"
                alternatives[label]=fits.getdata(file).ravel().astype(float)
                archive[key+"_constant_co"]=alternatives[label].astype(np.float32)
        results[family]={}
        for tag,names in (("full",np.ones_like(keep)),("retained",keep)):
            result={}
            indexed=[]
            for j,label in enumerate(("base","radial")):
                A=matrices[2*i+j]
                lookup={}
                for case,design in variants(A,alternatives.get(label),radial_ic):
                    M=design[names]
                    fit=supported_fit(data[names],M)
                    mu=M@fit.scale
                    weight=M/np.sqrt(mu)[:,None]
                    usable=np.linalg.norm(weight,axis=0)>0
                    singular=np.linalg.svd(weight[:,usable]/np.linalg.norm(weight[:,usable],axis=0),
                                           compute_uv=False)
                    baseline=matrices[2*i+(1-j)]
                    differential=np.sum(baseline[names,:2]-A[names,:2],axis=1)/np.sqrt(mu)
                    residual=perpendicular(differential,nuisance_basis(weight))
                    lookup[case]={"deviance":fit.deviance,"free_nominal_columns":int(usable.sum()),
                                  "normalized_singular_values":singular.tolist(),
                                  "retained_fraction_of_projected_transport_information":
                                    float(np.dot(residual,residual)/np.dot(differential,differential))}
                result[label]=lookup
                indexed.append(lookup)
            result["contrasts"]={k:indexed[1][k]["deviance"]-indexed[0][k]["deviance"] for k in indexed[0]}
            results[family][tag]=result
    a.out.mkdir(parents=True,exist_ok=True)
    payload={"results":results,"scope":"Publicly available and separately folded positive CO and lepton maps. "
               "Gas bands add independent nonnegative amplitudes. For calibrated grids a same-grid "
               "constant-CO template was unavailable. This is a profiled shape sensitivity, "
               "without inferred population weights or a Bayes factor."}
    (a.out/"observed_nuisance_profile.json").write_text(json.dumps(payload,indent=2)+"\n")
    np.savez_compressed(a.out/"nuisance_response_bank.npz",**archive)
    fig,ax=plt.subplots(figsize=(8.2,3.5),layout="constrained")
    for i,(family,modes) in enumerate(results.items()):
        reported=modes["full"]["contrasts"]
        ax.plot(np.arange(3),list(reported.values()),"o-",label=family.capitalize())
    ax.set(xticks=np.arange(3),xticklabels=["Nominal","Physical mixture","Gas spectral freedoms"],
           ylabel="Radial minus conventional deviance")
    ax.axhline(0,ls="--",color="#444",linewidth=.65)
    ax.legend(frameon=False,ncols=3)
    fig.savefig(a.out/"observed_nuisance_profile.pdf")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("atlas","alt-atlas","fold","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    nuisance_pairs(parser.parse_args())
