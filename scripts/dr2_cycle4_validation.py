"""Validate IceTracks conditioning after pooling cells and allowing controlled RA errors."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom, norm

from dr2_cycle3_likelihood import MODELS
from residual_sky.cycle3_tracks import conditional_kl, conditional_ra, multinomial_injection


STRENGTHS=np.array([0.,25.,50.,100.,250.,500.,1000.,1750.,2500.])
PROFILE=np.unique(np.r_[STRENGTHS,np.geomspace(7,5000,38)])


def pool(arr, angular_groups=1, declination_factor=2, ra_factor=3):
    semester,nd,ne,ns,nr=arr.shape
    dims=(semester,nd//declination_factor,declination_factor,ne,angular_groups,ns//angular_groups,
          nr//ra_factor,ra_factor)
    return arr.reshape(dims).sum(axis=(2,5,7))


def prepare(source, grouping):
    observed=pool(source["observed"],**grouping)
    nr=observed.shape[-1]
    count=observed.reshape(-1,nr)
    total=count.sum(axis=1)
    use=total>0
    labels=[MODELS[2],MODELS[3]]
    shapes={}
    for label in labels:
        original=source[label+"_reconstructed"]
        pooled=pool(original,**grouping)
        np.testing.assert_allclose(pooled.sum(),original.sum(),rtol=1e-10)
        shapes[label]=pooled.reshape(-1,nr)[use]/original.sum()
    return count[use],total[use],shapes


def true_ra(total,signal,strength,case):
    """Alternative conditional allocations on the same observed group totals."""
    if case=="uniform_plugin":
        return conditional_ra(total,signal,strength)
    group=np.maximum(.5,total-strength*signal.sum(axis=1)) if case=="decontaminated_total" else total
    phase=(np.arange(signal.shape[1])+.5)*2*np.pi/signal.shape[1]
    background=np.ones(signal.shape[1])/signal.shape[1]
    if case.startswith("harmonic"):
        angle=0 if case.endswith("zero") else np.pi/2
        background*=1+.003*np.cos(phase-angle)
    return (group[:,None]*background+strength*signal)/(group+strength*signal.sum(axis=1))[:,None]


def statistical_rank(draws,cover=.9,confidence=.95):
    """One-based upper order-statistic rank with specified simulation confidence."""
    rank=int(binom.ppf(confidence,draws,cover))+1
    if rank>draws:
        raise ValueError("Insufficient simulations for the coverage requirement")
    return rank


def trials(rng,total,prob,basis,index,draws):
    out=[]
    for start in range(0,draws,32):
        simulated=multinomial_injection(rng,total,prob,min(draws-start,32))
        likelihood=simulated.reshape(len(simulated),-1).astype(float)@basis.T
        out.extend(2*(likelihood.max(axis=1)-likelihood[:,index]))
    return np.array(out)


def lower_wilson(p,n):
    z=norm.ppf(.95)
    den=1+z*z/n
    return (p+z*z/(2*n)-z*np.sqrt(p*(1-p)/n+z*z/(4*n*n)))/den


def calibrate(observed,total,shape,draws,seed):
    rng=np.random.default_rng(seed)
    basis=np.stack([np.log(conditional_ra(total,shape,s)*shape.shape[1]).ravel()
                    for s in PROFILE])
    obs=basis@observed.ravel()
    rank=statistical_rank(draws)
    cases=("uniform_plugin","decontaminated_total","harmonic_zero","harmonic_quadrature")
    bounds=[]
    for strength in STRENGTHS:
        index=int(np.flatnonzero(PROFILE==strength)[0])
        probabilities={label:true_ra(total,shape,strength,label) for label in cases}
        training={name:trials(rng,total,prob,basis,index,draws)
                  for name,prob in probabilities.items()}
        conditional=np.partition(training["uniform_plugin"],rank-1)[rank-1]
        cut=max(np.partition(stat,rank-1)[rank-1] for stat in training.values())
        rows={}
        for name,probability in probabilities.items():
            validation=trials(rng,total,probability,basis,index,draws)
            cov=float((validation<=cut).mean())
            rows[name]={"coverage_conservative_cut":cov,
                        "coverage_uniform_cut":float((validation<=conditional).mean()),
                        "lower_one_sided_95":float(lower_wilson(cov,draws))}
        bounds.append({"injected_preconditioning_events":float(strength),"scenario_validation":rows,
                       "conservative_cut":float(cut),"uniform_cut":float(conditional),
                       "observed_twice_profile_loss":float(2*(obs.max()-obs[index]))})
        print(seed,strength,min(row["coverage_conservative_cut"] for row in rows.values()),flush=True)
    return {"observed_best_grid_events":float(PROFILE[obs.argmax()]),
            "calibration":bounds,"grid_events":PROFILE.tolist(),
            "observed_twice_profile_loss":(2*(obs.max()-obs)).tolist()}


def run(a):
    a.out.mkdir(parents=True,exist_ok=True)
    big=np.load(a.large)
    small=np.load(a.small)
    np.testing.assert_array_equal(big["observed"],small["observed"])
    groups={"fine":{"angular_groups":3,"declination_factor":1,"ra_factor":1},
            "primary":{"angular_groups":1,"declination_factor":2,"ra_factor":3},
            "coarse":{"angular_groups":1,"declination_factor":3,"ra_factor":4}}
    result={"events":int(big["observed"].sum()),"pooling":{},"coverage":{},
            "replicates_per_strength_case_and_panel":a.draws,
            "scope":"Bounds are calibrated and validated on the listed finite strength grid. "
                    "The RA dipole stress is 0.3% in two fixed phases. "
                    "The validation pertains to the listed conditional experiments."}
    for name,group in groups.items():
        observed,total,shapes=prepare(big,group)
        _,_,other=prepare(small,group)
        keys=list(shapes)
        def distance(x,models):
            return np.sqrt(2*conditional_kl(total,models[keys[0]],models[keys[1]],x))
        record={"lost_rows_without_observed_events":int(big["observed"].size/
                    big["observed"].shape[-1]/group["declination_factor"]/3*group["angular_groups"]-len(total)),
                "grouping":group,"normalized_shape_l1":{k:float(abs(shapes[k]-other[k]).sum()) for k in keys},
                "asimov_distance_250":float(distance(250,shapes)),
                "independent_integration_asimov_distance_250":float(distance(250,other)),
                "three_distance_events":float(brentq(lambda x:distance(x,shapes)-3,0,10000))}
        result["pooling"][name]=record
        if name=="primary":
            for j,key in enumerate(keys):
                result["coverage"][key]=calibrate(observed,total,shapes[key],a.draws,930145+j)
    (a.out/"conditional_validation.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.6),layout="constrained")
    for key,pal in zip(result["coverage"],("#286978","#a4623d")):
        rows=result["coverage"][key]["calibration"]
        label="Conventional" if "base_" in key else "Radial"
        minimum=[min(q["coverage_conservative_cut"] for q in row["scenario_validation"].values()) for row in rows]
        axes[0].plot(STRENGTHS,minimum,"o-",color=pal,label=label)
        profile=result["coverage"][key]
        axes[1].plot(profile["grid_events"],profile["observed_twice_profile_loss"],color=pal,label=label)
    axes[0].set(xlabel="Injected unconditioned tracks",ylabel="Smallest holdout coverage",ylim=(.80,1.01))
    axes[0].axhline(.9,ls="--",color="#777",linewidth=.7)
    axes[1].set(xlabel="Expected unconditioned tracks",ylabel="Observed conditional profile loss",xlim=(0,1500))
    axes[0].legend(frameon=False)
    fig.savefig(a.out/"conditional_validation.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("large","small","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--draws",type=int,default=1500)
    run(p.parse_args())
