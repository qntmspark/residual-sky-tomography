"""Diagnose transport-class collapse on physically grouped, detector-folded model holdouts."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import eye, load_npz
from scipy.sparse.linalg import factorized
from scipy.stats import binomtest

from graph_cycle3_model_holdout import GROUPS as EARLIER, field, grouped
from residual_sky.identifiability import nuisance_basis, perpendicular


GROUPS={**EARLIER,"regenerated":(*EARLIER["regenerated"],"calibrated_base","calibrated_radial")}


def assemble(a):
    with fits.open(a.atlas,checksum=True) as h:
        base=grouped(h["PREDICTION"].data)
        tags=h["PARAMETERS"].data["COMPONENT"]
        fitted=np.stack([grouped(h[tag].data) for tag in tags])
        nominal=np.stack([grouped(x) for x in h["DESIGN"].data])
    ref=np.sqrt(base.ravel())
    derivatives=nominal.reshape(len(nominal),-1).T/ref[:,None]
    log_energy=np.log(np.array([5.62,17.78,56.2,177.8])/10)
    basis=nuisance_basis(np.column_stack((derivatives,derivatives*np.repeat(log_energy,4320)[:,None])))
    bank={}
    for group, names in GROUPS.items():
        templates=[]
        for case in names:
            if case.startswith("calibrated"):
                raw=np.stack([grouped(fits.getdata(a.new_fold/f"{case}_{tag}/prediction.fits"))
                              for tag in ("hi","h2")])
            else:
                raw=field(a,group,case)
            scale=fitted[:2].sum(axis=(1,2))/raw.sum(axis=(1,2))
            templates.append(np.concatenate((raw*scale[:,None,None],fitted[2:])))
        bank[group]=np.array(templates)
    with fits.open(a.unknown_atlas) as h:
        unknown=grouped(h["PREDICTION"].data)
    return base,ref,basis,bank,unknown,log_energy


def score(features,templates,class_ids,unit=False):
    # Feature normalization changes both the nearest direction and the radius
    # used to reject out-of-bank alternatives.
    distances=(np.sum(features**2,axis=1)[:,None]+np.sum(templates**2,axis=1)[None,:]
             -2*features@templates.T)
    if unit:
        fn=np.maximum(np.linalg.norm(features,axis=1),1e-30)
        tn=np.maximum(np.linalg.norm(templates,axis=1),1e-30)
        selected=np.argmax((features@templates.T)/fn[:,None]/tn[None,:],axis=1)
    else:
        selected=np.argmin(distances,axis=1)
    return class_ids[selected],np.sqrt(np.maximum(distances[np.arange(len(features)),selected],0.))


def run(a):
    base,ref,basis,bank,unknown,energy=assemble(a)
    graphs={name:load_npz(a.graphs/f"graph_{name}.npz").tocsc() for name in ("angular","joint_gas")}
    views={"matched":(None,0.,False), "graph":("joint_gas",.7,False),
           "unit_matched":(None,0.,True), "angular":("angular",.7,False),
           "graph_weak":("joint_gas",.2,False), "graph_strong":("joint_gas",2.,False)}
    result={"models_by_group":GROUPS,"results":{},"seed":402982,
            "draws_per_case":a.draws,"feature_views":views,
            "scope":"Ten actual forward-folded configurations and four held-out provenance groups. "
                    "Original and locally recalibrated grids share the same held-out group. Distance "
                    "thresholds use inner group holdouts only. Unknown data use a separate folded "
                    "alternate foreground and an independently generated Poisson sample."}
    rng=np.random.default_rng(402982)
    obs_samples={}
    for group,field_set in bank.items():
        obs_samples[group]=np.stack([
           rng.poisson(np.einsum("ike,kep->iep",
               np.exp(rng.normal(0,.055,size=(a.draws,len(parts),1))+
                      rng.normal(0,.025,size=(a.draws,len(parts),1))*energy[None,None,:]),parts))-base
           for parts in field_set])
    unknown_draw=rng.poisson(unknown,size=(a.draws,*unknown.shape))-base
    for name,(graph_name,strength,unit) in views.items():
        solve=None
        if graph_name:
            graph=graphs[graph_name]
            system=eye(graph.shape[0],format="csc")+strength/graph.diagonal().mean()*graph
            solve=factorized(system)

        def apply(x):
            if solve is not None:
                shape=x.shape
                x=solve(x.reshape(-1,shape[-1]).T).T.reshape(shape)
            return perpendicular(x.reshape(len(x),-1)/ref,basis)

        models={group:apply(f.sum(axis=1)-base) for group,f in bank.items()}
        observed={key:[apply(batch) for batch in samples] for key,samples in obs_samples.items()}
        alternate=apply(unknown_draw)
        # Score complete model pairs and observations together only after the
        # train-group threshold has been fixed.
        values={}
        for held,trainset in models.items():
            pool={k:v for k,v in models.items() if k!=held}
            train=np.concatenate(list(pool.values()))
            cl=np.concatenate([np.arange(len(v))%2 for v in pool.values()])
            centre=np.array([np.mean(train[cl==i],axis=0) for i in (0,1)])
            distance=np.linalg.norm(trainset[:,None,:]-centre[None,:,:],axis=-1)
            threshold_draws=[]
            for calibrate,model in pool.items():
                leaves={k:v for k,v in pool.items() if k!=calibrate}
                c=np.concatenate(list(leaves.values()))
                tags=np.concatenate([np.arange(len(v))%2 for v in leaves.values()])
                for i in range(len(model)):
                    feature=observed[calibrate][i][:a.draws//2]
                    _,dist=score(feature,c,tags,unit)
                    threshold_draws.extend(dist)
            threshold=float(np.quantile(threshold_draws,.90))
            in_family=np.concatenate([score(observed[key][i][:a.draws//2],train,cl,unit)[1]
                                      for key,model in pool.items() for i in range(len(model))])
            tightened=float(np.quantile(in_family,.90))
            all_pred=[]
            all_values=[]
            chosen=[]
            strict=[]
            for i in range(len(trainset)):
                hits,quality=score(observed[held][i],train,cl,unit)
                all_pred.append(hits==i%2)
                chosen.append(quality<=threshold)
                strict.append(quality<=tightened)
                all_values.append(float(np.mean(hits==1)))
            correct=np.array(all_pred)
            select=np.array(chosen)
            strict=np.array(strict)
            _,q=score(alternate,train,cl,unit)
            acceptance=q<=threshold
            limits=binomtest(int(acceptance.sum()),len(acceptance)).proportion_ci()
            # Repeated Poisson draws keep the physical cases fixed.
            rate=correct.mean(axis=1)
            resampler=np.random.default_rng(885210)
            accuracies=resampler.binomial(a.draws,rate,size=(4000,len(rate))).mean(axis=1)/a.draws
            values[held]={"centroid_separation":float(np.linalg.norm(centre[0]-centre[1])),
                          "mean_within_training_class_centroid_distance":float(np.linalg.norm(train-centre[cl],axis=1).mean()),
                          "held_out_model_centroid_distances":distance.tolist(),
                          "held_out_radial_assignment_rates":all_values,
                          "balanced_accuracy":float(correct.mean()),"coverage":float(select.mean()),
                          "conditional_accuracy":float(correct[select].mean()) if select.any() else None,
                          "balanced_accuracy_repeat_poisson_95":np.quantile(accuracies,[.025,.975]).tolist(),
                          "unknown_false_acceptance":float(acceptance.mean()),
                          "unknown_false_acceptance_repeat_poisson_95":[limits.low,limits.high],
                          "in_family_distance_sensitivity":{"coverage":float(strict.mean()),
                              "conditional_accuracy":float(correct[strict].mean()) if strict.any() else None,
                              "unknown_false_acceptance":float(np.mean(q<=tightened)),
                              "training_threshold":tightened},
                          "distance_threshold_training_only":threshold}
        result["results"][name]=values
        print(name,flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"holdout_geometry.json").write_text(json.dumps(result,indent=2)+"\n")
    draw(result,a.out/"holdout_geometry.pdf")


def draw(result,path):
    fig,axes=plt.subplots(1,3,figsize=(9.2,3.55),layout="constrained",sharex=True,sharey=True)
    methods=("matched","graph","unit_matched","angular")
    labels=("Count templates","Gas graph","Unit directions","Angular Graph")
    groups=("Released","Regenerated","Transport","Source gradient")
    for i,name in enumerate(methods):
        report=result["results"][name]
        x=np.arange(len(groups))+.18*(i-1.5)
        strict=[q["in_family_distance_sensitivity"] for q in report.values()]
        values=np.array([q["balanced_accuracy"] for q in report.values()])
        bounds=np.array([q["balanced_accuracy_repeat_poisson_95"] for q in report.values()])
        color=("#345f81","#bd613e","#567d60","#79508f")[i]
        axes[0].errorbar(x,values,yerr=np.maximum(abs(bounds.T-values),0.),
                         fmt="o",ms=3.4,color=color,elinewidth=.75,label=labels[i])
        axes[1].scatter(x,[q["coverage"] for q in strict],s=13,color=color)
        accuracy=[q["conditional_accuracy"] if q["conditional_accuracy"] is not None else np.nan for q in strict]
        axes[2].scatter(x,accuracy,s=13,color=color)
    axes[0].axhline(.5,color="#535350",linewidth=.7,linestyle="--")
    axes[2].axhline(.5,color="#535350",linewidth=.7,linestyle="--")
    for ax in axes:
        ax.set(xticks=np.arange(len(groups)),xticklabels=groups,ylim=(.33,1.033))
        ax.tick_params(axis="x",rotation=25,labelsize=8)
    axes[0].set_title("Balanced accuracy",fontsize=10)
    axes[1].set_title("Retained coverage",fontsize=10)
    axes[2].set_title("Accuracy among retained",fontsize=10)
    axes[0].set_ylabel("Fraction")
    axes[0].legend(frameon=False,fontsize=7,loc="lower right")
    fig.savefig(path)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field_ in ("atlas","unknown-atlas","graphs","new-fold","old-fold","out"):
        p.add_argument("--"+field_,type=Path,required=True)
    p.add_argument("--draws",type=int,default=160)
    run(p.parse_args())
