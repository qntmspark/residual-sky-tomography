"""Apply real gas graphs to signed archival LAT residuals with conditional nulls."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from scipy import sparse

from residual_sky.graph_methods import bilinear
from residual_sky.identifiability import nuisance_basis, perpendicular
from graph_cycle2 import COMPONENTS


def load_arrays(atlas,source_mask):
    with fits.open(atlas) as h:
        source=h["SOURCE_KEEP"].data.astype(bool).ravel()
        keep=source if source_mask else np.full_like(source,True)
        group=lambda img:img.reshape(4,4,-1).sum(axis=1)[:,keep]
        n=group(h[0].data)
        mean=group(h["PREDICTION"].data)
        templates=np.stack([group(h[tag].data) for tag in COMPONENTS],axis=-1)
    weight=np.sqrt(mean)
    basis=nuisance_basis((templates/weight[...,None]).reshape(-1,len(COMPONENTS)))
    return n,mean,weight,basis,keep


def remove_boundary_edges(operator,keep):
    retained=operator[keep][:,keep].tocsr()
    correction=np.asarray(retained.sum(axis=1)).ravel()
    retained=retained-sparse.diags(correction)
    return retained/retained.diagonal().sum()


def analyze(atlas,graph_folder,source_mask,draws,seed):
    n,mean,w,basis,keep=load_arrays(atlas,source_mask)
    paths=sorted(p for p in graph_folder.glob("graph_*.npz") if p.name!="graph_covariates.npz")
    operators={p.stem.removeprefix("graph_"):remove_boundary_edges(sparse.load_npz(p),keep) for p in paths}
    rng=np.random.default_rng(seed)
    chunks=[]
    # A fixed null model with a linearized foreground refit; Poisson random
    # draws retain the heteroscedastic and sparse-bin counting distribution.
    for k in range(0,draws,40):
        size=min(draws-k,40)
        sample=rng.poisson(mean,size=(size,*mean.shape))
        chunks.append(perpendicular(((sample-mean)/w).reshape(size,-1),basis).reshape(size,*mean.shape))
    null=np.concatenate(chunks)
    observed=perpendicular(((n-mean)/w).ravel(),basis).reshape(n.shape)
    raw={}; obs={}
    for label,lap in operators.items():
        raw[label]=bilinear(null.reshape(-1,n.shape[-1]),lap,
                            null.reshape(-1,n.shape[-1])).reshape(draws,len(n))
        obs[label]=bilinear(observed,lap,observed)
    shape={}
    for name,x in raw.items():
        z=(obs[name]-x.mean(axis=0))/x.std(axis=0,ddof=1)
        standardized=(x-x.mean(axis=0))/x.std(axis=0,ddof=1)
        q0=np.max(np.abs(z))
        q=np.max(np.abs(standardized),axis=1)
        shape[name]={"observed_energy":obs[name].tolist(),
                     "null_mean":x.mean(axis=0).tolist(),"standardized_excess":z.tolist(),
                     "energy_scan_p":float((1+np.sum(q>=q0))/(draws+1))}
    controls=[name for name in shape if name.startswith("shift_")]
    report={"observed_counts":int(n.sum()),"nuisance_rank":basis.shape[1],"retained_pixels":int(keep.sum()),
            "null_draws":draws,"results":shape,
            "joint_vs_shift_rank_descriptive":int(1+sum(
                max(np.abs(shape[name]["standardized_excess"]))>=
                max(np.abs(shape["joint_gas"]["standardized_excess"])) for name in controls))}
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas",type=Path,nargs="+",required=True)
    p.add_argument("--graphs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--draws",type=int,default=480)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    result={}
    for path in args.atlas:
        for mask in (False,True):
            key=path.stem+("_source_keep" if mask else "_all")
            result[key]=analyze(path,args.graphs,mask,args.draws,4411)
            print(key,result[key]["results"]["joint_gas"],flush=True)
    (args.out/"observed_graphs.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(8.4,4.4),layout="constrained")
    bands=np.arange(4)
    for i,(key,case) in enumerate(result.items()):
        data=case["results"]["joint_gas"]["standardized_excess"]
        ax.plot(bands,data,marker=("o" if i%2==0 else "s"),label=key.replace("_residual","").replace("_"," "))
    ax.axhline(0,color="#666666",linewidth=.7)
    ax.set(xticks=bands,xticklabels=["3.16–10","10–31.6","31.6–100","100–316"],
           xlabel="Reconstructed energy [GeV]",ylabel="Gas-graph energy above fitted null [SD]")
    ax.legend(frameon=False,fontsize=8)
    fig.savefig(args.out/"observed_graphs.pdf")


if __name__=="__main__":
    main()
