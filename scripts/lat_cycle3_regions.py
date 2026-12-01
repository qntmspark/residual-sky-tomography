"""Compare independent LAT observing epochs and fixed Galactic sky sectors."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from residual_sky.cycle3_stats import PoissonDesign


FAMILIES=("base_min","gamma_optimized_min")


def read(path):
    with fits.open(path,checksum=True) as h:
        return h[0].data.copy(),np.moveaxis(h["DESIGN"].data.astype(float),0,-1),h["SOURCE_KEEP"].data.astype(bool)


def fit(counts,design,keep):
    region=np.broadcast_to(keep,counts.shape)
    result=PoissonDesign(design[region]).fit(counts[region])
    return {"selected_photons":int(counts[region].sum()),"deviance":result.deviance,
            "conditional_scales":result.scale.tolist()}


def run(a):
    directories={"early":a.early,"late":a.late,"combined":a.combined}
    sets={}
    count={}
    for epoch,directory in directories.items():
        n,_,keep=read(directory/"base_min_full.fits")
        count[epoch]=n
        x=89.5-np.arange(n.shape[-1])
        y=np.arange(n.shape[-2])-11.5
        lon,lat=np.meshgrid(x,y)
        conditions={
            "west":lon<-30,"inner":abs(lon)<30,"east":lon>30,
            "no_center":(abs(lon)>=8)|(abs(lat)>=4),
            "off_plane_in_window":abs(lat)>=7,"retained":keep,
        }
        fit_results={}
        for family in FAMILIES:
            observed,design,_=read(directory/f"{family}_full.fits")
            np.testing.assert_array_equal(n,observed)
            fit_results[family]={label:fit(n,design,select) for label,select in conditions.items()}
        sets[epoch]={"photon_count":int(n.sum()),"results":fit_results}
        sets[epoch]["delta_radial_minus_conventional"]={
            label:fit_results[FAMILIES[1]][label]["deviance"]-fit_results[FAMILIES[0]][label]["deviance"]
            for label in conditions}
    np.testing.assert_array_equal(count["early"]+count["late"], count["combined"])
    payload={"observing_epochs":sets,"counts_add_exactly":True,
             "scope":"Independent early and late photon samples. The combined epoch and overlapping subsets "
                     "are comparison views. Each region separately refits the same nominal component set."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"epoch_and_region_checks.json").write_text(json.dumps(payload,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(8.2,4),layout="constrained")
    labels=list(sets["early"]["delta_radial_minus_conventional"])
    for j,(epoch,color) in enumerate((("early","#436780"),("late","#ab6b48"),("combined","#497c6b"))):
        x=np.arange(len(labels))+(j-1)*.22
        ax.bar(x,[sets[epoch]["delta_radial_minus_conventional"][key] for key in labels],
               width=.2,label=epoch,color=color)
    ax.set_xticks(np.arange(len(labels)),[x.replace("_"," ") for x in labels],rotation=18)
    ax.set_ylabel("Released radial minus conventional deviance")
    ax.axhline(0,color="black",linewidth=.65)
    ax.legend(frameon=False,ncols=3)
    fig.savefig(a.out/"epoch_and_region_checks.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("early","late","combined","out"):
        p.add_argument(f"--{name}",type=Path,required=True)
    run(p.parse_args())
