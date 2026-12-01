"""Re-evaluate the frozen Cycle 2 classifier with paired and selective validation."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import softmax

from graph_cycle2 import (LABELS,assignments,campaign,characterize,detection,lda,nuisance,plan,setup)


def temperature(validation):
    scores=np.concatenate(validation)
    y=np.concatenate([np.full(len(s),i) for i,s in enumerate(validation)])
    def loss(logt):
        prob=softmax(scores/np.exp(logt),axis=1)
        return float(-np.log(np.maximum(prob[np.arange(len(y)),y],1e-40)).mean())
    return float(np.exp(minimize_scalar(loss,bounds=(-4,4),method="bounded").x))


def metrics(predict,threshold,detect,probability):
    accepted=predict!=len(LABELS)
    bins=np.stack([np.bincount(p,minlength=len(LABELS)+1) for p in predict])
    truth=np.arange(len(LABELS))[:,None]
    correct=predict==truth
    return {"confidence_margin_threshold":threshold,"balanced_accuracy":float(correct.mean(axis=1).mean()),
            "coverage":float(accepted.mean()),"accuracy_among_accepted":float(correct.sum()/accepted.sum()),
            "precision":(np.diag(bins)/np.maximum(bins[:,:len(LABELS)].sum(axis=0),1)).tolist(),
            "recall":correct.mean(axis=1).tolist(),"confusion":bins.tolist(),
            "per_class_accuracy_after_detection":[float(np.mean(ok[detect[k]])) if np.any(detect[k]) else None
                                                       for k,ok in zip(LABELS,correct)],
            "held_out_multiclass_brier":float(np.square(probability-np.eye(len(LABELS))[:,None,:]).sum(axis=-1).mean())}


def run(a):
    config=json.loads(a.config.read_text())
    model,sky,angular,graph=setup(a.atlas,a.graphs,config["simulation_roi_stride"])
    alternative,*_=setup(a.alternate,a.graphs,config["simulation_roi_stride"])
    planner=plan(model,sky,angular,graph,config)
    dev,val,final=(campaign(config,phase,model,sky,angular,graph,planner)
                   for phase in ("development","validation","held_out"))
    _,detect,_=detection(val,final,config["max_background_false_positive"])
    rng=np.random.default_rng(170750)
    # This unknown class uses an alternate actual response-folded
    # baseline and stochastic nuisance variation without an injected label.
    draws=np.stack([nuisance(rng,alternative,"held_out") for _ in range(480)])
    unknown=characterize(rng.poisson(draws/2),rng.poisson(draws/2),np.zeros_like(draws),planner,graph,angular,config["spectral_steps"])
    evidence={"class_order":LABELS,"methods":{},"paired_bootstrap":{}}
    correctness={}
    for method in ("bank","graph","combined"):
        classify=lda(dev,method)
        validation=[classify(val[k][method]) for k in LABELS]
        hold=[classify(final[k][method]) for k in LABELS]
        margin=np.concatenate([assignments(score,0.)[1] for score in validation])
        true_margins=np.concatenate([assignments(score,0.)[1][np.argmax(score,axis=1)==i]
                                     for i,score in enumerate(validation)])
        temp=temperature(validation)
        probability=softmax(np.stack(hold)/temp,axis=-1)
        threshold=float(np.quantile(true_margins,.15))
        pred=np.stack([assignments(h,threshold)[0] for h in hold])
        row=metrics(pred,threshold,detect,probability)
        row["validation_softmax_temperature"]=temp
        row["selective_curve"]=[]
        scores=classify(unknown[method])
        other=assignments(scores,threshold)[0]
        row["unknown_alternate_foreground_assigned_fraction"]=float(np.mean(other!=len(LABELS)))
        row["unknown_alternate_foreground_assignment"]=(np.bincount(other,minlength=len(LABELS)+1)/len(other)).tolist()
        for q in (0.,.15,.3,.5,.65,.8,.9):
            cut=float(np.quantile(margin,q))
            guesses=np.stack([assignments(h,cut)[0] for h in hold])
            measured=metrics(guesses,cut,detect,probability)
            row["selective_curve"].append({key:measured[key] for key in
                                          ("coverage","balanced_accuracy","accuracy_among_accepted")})
        correctness[method]=pred==np.arange(len(LABELS))[:,None]
        evidence["methods"][method]=row
    for against in ("bank","graph"):
        difference=correctness["combined"].astype(int)-correctness[against]
        bootstrap=[rng.choice(row,size=(4000,len(row)),replace=True).mean(axis=1) for row in difference]
        values=np.mean(bootstrap,axis=0)
        evidence["paired_bootstrap"][f"combined_minus_{against}"]={
            "difference":float(difference.mean()),"percentile_95":np.quantile(values,[.025,.975]).tolist(),
            "draws":4000,"resampling_unit":"physical sky within class"}
    evidence["scope"]="Cycle 2 seeds, feature banks and approximate synthetic signal response. Separate frozen unknown-class experiment with an alternate folded HERMES foreground."
    a.out.mkdir(exist_ok=True,parents=True)
    (a.out/"classifications.json").write_text(json.dumps(evidence,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(9.,3.8),layout="constrained")
    for name,row in evidence["methods"].items():
        curve=row["selective_curve"]
        axes[0].plot([x["coverage"] for x in curve],[x["accuracy_among_accepted"] for x in curve],"o-",label=name)
        axes[1].plot(np.arange(len(LABELS)),row["recall"],"o-",label=name)
    axes[0].set(xlabel="Retained coverage",ylabel="Accuracy among assignments")
    axes[1].set(xlabel="True simulation class",ylabel="Recall",xticks=np.arange(len(LABELS)),xticklabels=LABELS)
    axes[1].tick_params(axis="x",labelrotation=35)
    axes[0].legend(frameon=False)
    fig.savefig(a.out/"classifications.pdf")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("config","atlas","alternate","graphs","out"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    run(parser.parse_args())
