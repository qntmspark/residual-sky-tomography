"""Assess transport classification with entire forward-folded model pairs held out."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import load_npz

from residual_sky.graph_methods import graph_ridge
from residual_sky.identifiability import nuisance_basis,perpendicular


GROUPS={
    "released":("released_base","released_radial"),
    "regenerated":("original_base","original_radial"),
    "transport_variants":("trial_base_halo_low","trial_radial_diffusion_low"),
    "source_gradient_variants":("trial_base_lorimer","trial_radial_slope_high"),
}


def grouped(x):
    return np.asarray(x,dtype=float).reshape(4,4,4320).sum(axis=1)


def field(a,group,name):
    if group in ("released","regenerated"):
        root=a.new_fold
        column=[f"{name}_hi",f"{name}_h2_radco"]
    else:
        root=a.old_fold
        column=[f"{name}_hadronic_hi",f"{name}_hadronic_h2"]
    return np.stack([grouped(fits.getdata(root/k/"prediction.fits")) for k in column])


def run(a):
    with fits.open(a.atlas,checksum=True) as h:
        base=grouped(h["PREDICTION"].data)
        tags=h["PARAMETERS"].data["COMPONENT"]
        source=np.stack([grouped(h[tag].data) for tag in tags])
        nominal=np.stack([grouped(x) for x in h["DESIGN"].data])
    ref=np.sqrt(base.ravel())
    projected=nominal.reshape(len(nominal),-1).T/ref[:,None]
    e=np.log(np.array([5.62,17.78,56.2,177.8])/10)
    basis=nuisance_basis(np.column_stack((projected,projected*np.repeat(e,4320)[:,None])))
    bank={}
    for group,models in GROUPS.items():
        pair=[]
        for name in models:
            raw=field(a,group,name)
            h_norm=source[:2].sum(axis=(1,2))/raw.sum(axis=(1,2))
            pair.append(np.concatenate((raw*h_norm[:,None,None],source[2:])))
        bank[group]=np.stack(pair)
    graphs={name:load_npz(a.graphs/f"graph_{name}.npz") for name in ("angular","joint_gas")}
    prediction={method:{} for method in ("matched","angular","joint_gas")}
    checks={}
    for fold,(held,models) in enumerate(bank.items()):
        data=np.stack([means.sum(axis=0)-base for name,available in bank.items() if name!=held
                     for means in available])
        transforms={"matched":data,**{n:graph_ridge(g,data,.7) for n,g in graphs.items()}}
        prepared={}
        for method,template in transforms.items():
            use=perpendicular(template.reshape(len(template),-1)/ref,basis)
            # Euclidean distance in the whitened nuisance complement. The
            # simulated fields are amplitudes, so their lengths carry evidence.
            prepared[method]=(use,np.sum(use**2,axis=1)/2)
        rng=np.random.default_rng(429202+fold)
        checks[held]={}
        for j,t in enumerate(models):
            arr=[]
            for _ in range(a.draws):
                slopes=rng.normal(0,.025,len(t))
                amplitude=rng.lognormal(0,.055,len(t))
                mean=np.einsum("ke,kep->ep",amplitude[:,None]*np.exp(slopes[:,None]*e[None,:]),t)
                obs=rng.poisson(mean)
                arr.append((obs-base).ravel()/ref)
            samples=np.stack(arr)
            for method,(x,bias) in prepared.items():
                score=samples@x.T-bias
                best=score.reshape(a.draws,-1,2).max(axis=1).argmax(axis=1)
                prediction[method].setdefault(held,[]).append(best==j)
    for method,items in prediction.items():
        for group,rows in items.items():
            checks[group][method]={"conventional_recall":float(rows[0].mean()),
                                   "radial_recall":float(rows[1].mean()),
                                   "balanced_accuracy":float(np.mean(rows))}
    rng=np.random.default_rng(59308)
    bootstrap={}
    for method in ("angular","joint_gas"):
        differences=np.array([np.array(prediction[method][g],int)-np.array(prediction["matched"][g],int)
                              for g in GROUPS])
        group_means=differences.mean(axis=(1,2))
        model=np.mean(rng.choice(group_means,size=(4000,len(group_means)),replace=True),axis=1)
        noise=np.mean([rng.choice(x,size=(4000,len(x)),replace=True).mean(axis=1)
                       for x in differences.reshape(-1,a.draws)],axis=0)
        bootstrap[method]={"group_mean_difference":float(group_means.mean()),
                           "four_group_resampling_interval":np.quantile(model,[.025,.975]).tolist(),
                           "fixed_model_observation_resampling_interval":np.quantile(noise,[.025,.975]).tolist()}
    output={"model_groups":GROUPS,"observations_per_held_out_model":a.draws,
            "per_held_out_group":checks,"paired_comparison_with_conventional":bootstrap,
            "scope":"Eight distinct astrophysical models. Four paired model groups, each evaluated after holding "
                    "out both joint-provenance cases in that group. The four-group interval describes "
                    "the sampled scenario range. These folds share a detector and common nonhadronic backgrounds."}
    a.out.mkdir(exist_ok=True,parents=True)
    (a.out/"physical_group_holdout.json").write_text(json.dumps(output,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(8,3.7),layout="constrained")
    for shift,method,color in ((-.22,"matched","#345876"),(0,"angular","#b1754d"),(.22,"joint_gas","#407b6b")):
        value=[checks[g][method]["balanced_accuracy"] for g in GROUPS]
        ax.bar(np.arange(len(GROUPS))+shift,value,width=.20,label=method.replace("_"," "),color=color)
    ax.set(xticks=np.arange(len(GROUPS)),xticklabels=[x.replace("_"," ") for x in GROUPS],
           ylim=(0,1),ylabel="Held-out balanced accuracy")
    ax.tick_params(axis="x",labelrotation=14)
    ax.axhline(.5,color="#555",linewidth=.65,linestyle="--")
    ax.legend(frameon=False,ncols=3)
    fig.savefig(a.out/"physical_group_holdout.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("atlas","graphs","new_fold","old_fold","out"):
        p.add_argument(f"--{name.replace('_','-')}",type=Path,required=True)
    p.add_argument("--draws",type=int,default=320)
    run(p.parse_args())
