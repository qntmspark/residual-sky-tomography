"""Measure descriptive gas alignment against a broader matched rotation family."""
import argparse
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tracer_graph_cycle2 import control_match,tracers


def run(a):
    grid=np.load(a.graphs/"graph_covariates.npz")
    l,b=grid["lon"],grid["lat"]
    i,j,angle=grid["first"],grid["second"],grid["angle_deg"]
    hp,maps=tracers(a.cache)
    shifts=[s for s in range(-170,181,10) if abs(s)>=20]
    raw={}
    for shift in [0,*shifts]:
        hi,co=[hp.interpolate_bilinear_lonlat(((l+shift)%360)*u.deg,b*u.deg,m) for m in maps[:2]]
        hi=np.log(hi/1e20)
        co=np.arcsinh(co/2)
        spatial=(.015+.985*np.exp(-.5*((hi[i]-hi[j])/.35)**2))*(.015+.985*np.exp(-.5*((co[i]-co[j])/.7)**2))
        raw[shift]=np.exp(-.5*(angle/1.15)**2)*spatial
    result={"rotations_deg":shifts,"runs":{},
            "scope":"Descriptive controls with common angular bins and local weighted-degree targets. "
                    "Effective edge counts are recorded. No randomization p-value."}
    for path in a.atlases:
        with fits.open(path,checksum=True) as h:
            n=h[0].data.reshape(4,4,-1).sum(axis=1)
            mu=h["PREDICTION"].data.reshape(4,4,-1).sum(axis=1)
            use=h["SOURCE_KEEP"].data.ravel().astype(bool)
        r=(n-mu)/np.sqrt(mu)
        selected=use[i]&use[j]
        tail,head=i[selected],j[selected]
        all_vertices=np.unique(np.r_[tail,head])
        new_tail=np.searchsorted(all_vertices,tail)
        new_head=np.searchsorted(all_vertices,head)
        bins=np.digitize(angle[selected],[1.05,1.6,2.05])
        square=(r[:,tail]-r[:,head])**2
        target=raw[0][selected]
        goal=np.bincount(np.r_[new_tail,new_head],np.r_[target,target],minlength=len(all_vertices))
        scores={}
        for shift in [0,*shifts]:
            weights=(target if shift==0 else control_match(raw[shift][selected],target,new_tail,new_head,bins,len(all_vertices)))
            deg=np.bincount(np.r_[new_tail,new_head],np.r_[weights,weights],minlength=len(all_vertices))
            scores[str(shift)]={"roughness":(square@weights/(2*weights.sum())).tolist(),
                "weighted_degree_relative_rms":float(np.sqrt(np.mean(((deg-goal)/goal)**2))),
                "effective_edges":float(weights.sum()**2/(weights@weights))}
        values=np.stack([v["roughness"] for v in scores.values()])
        rank=1+np.sum(values[1:]>=values[0],axis=0)
        result["runs"][path.stem]={"model_score_rank_by_band":rank.tolist(),"scores":scores}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"rotation_controls.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axes=plt.subplots(1,len(result["runs"]),figsize=(9.,3.9),squeeze=False,layout="constrained")
    for ax,(name,table) in zip(axes.flat,result["runs"].items()):
        scores=np.array([row["roughness"] for row in table["scores"].values()])
        ax.boxplot(scores[1:],tick_labels=["3.16–10","10–31.6","31.6–100","100–316"])
        ax.scatter(np.arange(4)+1,scores[0],marker="D",color="#a55139",zorder=3,label="Physical alignment")
        ax.set(title=name.removesuffix("_masked").replace("_"," "),xlabel="Reconstructed energy [GeV]")
    axes[0,0].set_ylabel("Retained-sky graph roughness")
    axes[0,-1].legend(frameon=False)
    fig.savefig(a.out/"rotation_controls.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("cache","graphs","out"):
        p.add_argument(f"--{k}",type=Path,required=True)
    p.add_argument("--atlases",type=Path,nargs="+",required=True)
    run(p.parse_args())
