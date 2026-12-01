"""Conditional paired uncertainty of the LAT transport contrasts."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from residual_sky.cycle3_stats import PoissonDesign


PAIRS={
    "released":(("released_base_hi","released_base_h2_radco"),("released_radial_hi","released_radial_h2_radco")),
    "uncalibrated":(("original_base_hi","original_base_h2_radco"),("original_radial_hi","original_radial_h2_radco")),
    "calibrated":(("calibrated_base_hi","calibrated_base_h2"),("calibrated_radial_hi","calibrated_radial_h2")),
}


def designs(a):
    with fits.open(a.atlas,checksum=True) as h:
        n=h[0].data.ravel()
        common=h["DESIGN"].data[2:].astype(float).reshape(6,-1)
    frames=[]
    for duo in PAIRS.values():
        for atomic,molecular in duo:
            diffuse=[fits.getdata(a.fold/tag/"prediction.fits").ravel() for tag in (atomic,molecular)]
            frames.append(np.stack([*diffuse,*common],axis=1))
    return n,frames


def run(a):
    observed,frames=designs(a)
    solvers=[PoissonDesign(x) for x in frames]
    anchors=[m.fit(observed) for m in solvers]
    estimates=np.array([f.deviance for f in anchors]).reshape(-1,2)
    contrasts=estimates[:,1]-estimates[:,0]
    sources={"released_radial_best_fit":frames[1]@anchors[1].scale,
             "calibrated_radial_best_fit":frames[5]@anchors[5].scale}
    trials={}
    for j,(label,world) in enumerate(sources.items()):
        rng=np.random.default_rng(830322+j)
        samples=[]
        for i in range(a.draws):
            n=rng.poisson(world)
            co=np.array([m.fit(n,b.scale).deviance for m,b in zip(solvers,anchors)]).reshape(-1,2)
            delta=co[:,1]-co[:,0]
            samples.append([*delta,delta[2]-delta[1]])
        trials[label]=np.stack(samples)
    outcome={"trials_per_generating_world":a.draws,"seed_base":830322,"observed_contrasts":dict(zip(PAIRS,contrasts.tolist())),
              "observed_calibration_shift":float(contrasts[2]-contrasts[1]),
              "column_order":[*PAIRS,"calibration_shift"],"conditional_quantiles":{},
              "scope":"Conditional sampling variability under two different data-fitted count means. "
                    "All transport contrasts in a draw use the same events. Quantiles are sensitivity "
                    "intervals for these generating models rather than calibrated deviance significance."}
    for name,points in trials.items():
        outcome["conditional_quantiles"][name]=dict(zip(outcome["column_order"],np.quantile(points,[.025,.5,.975],axis=0).T.tolist()))
    a.out.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(a.out/"contrast_bootstrap.npz",**trials)
    (a.out/"transport_uncertainty.json").write_text(json.dumps(outcome,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(7.7,4.1),layout="constrained")
    x=np.arange(len(contrasts))
    for i,(name,values) in enumerate(outcome["conditional_quantiles"].items()):
        low,mid,high=np.array([values[k] for k in PAIRS]).T
        ax.errorbar(x+(i-.5)*.15,mid,yerr=np.stack((mid-low,high-mid)),fmt="o",
                    label=name.replace("_"," "))
    ax.scatter(x,contrasts,marker="D",color="#222222",label="Observed",zorder=3)
    ax.axhline(0,color="#777777",linewidth=.8)
    ax.set(xticks=x,xticklabels=list(PAIRS),ylabel="Radial minus conventional deviance")
    ax.legend(frameon=False,fontsize=8)
    fig.savefig(a.out/"transport_uncertainty.pdf")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("atlas","fold","out"):
        parser.add_argument(f"--{key}",type=Path,required=True)
    parser.add_argument("--draws",type=int,default=160)
    run(parser.parse_args())
