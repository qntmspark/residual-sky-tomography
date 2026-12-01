"""Compute conditional track profile tests, coverage and physical scenario counts."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.special import xlogy
from scipy.stats import norm

from residual_sky.cycle3_tracks import conditional_ra,conditional_kl,multinomial_injection


BASE="base_public_input"
RADIAL="radial_published_parameters"
MODELS=(f"{BASE}_high",f"{RADIAL}_high",f"{BASE}_high_xco",f"{RADIAL}_high_xco")


def prepare(data):
    observed=data["observed"].reshape(-1,data["observed"].shape[-1])
    totals=observed.sum(axis=1)
    keep=totals>0
    shapes={}
    for name in MODELS:
        arr=data[name+"_reconstructed"].reshape(observed.shape)
        shapes[name]=arr[keep]/arr.sum()
    return observed[keep],totals[keep],shapes


def calibrate(observed,background,shape,seed,draws):
    parameters=np.unique(np.r_[0,np.geomspace(1,5000,73),50,250,1000])
    basis=np.stack([np.log(conditional_ra(background,shape,t)*shape.shape[1]) for t in parameters])
    basis=basis.reshape(len(parameters),-1)
    profile=basis@observed.ravel()
    maximum=profile.max()
    best=float(parameters[profile.argmax()])
    output=[]
    rng=np.random.default_rng(seed)
    for truth in (0.,50.,250.,1000.):
        index=np.where(parameters==truth)[0][0]
        probabilities=conditional_ra(background,shape,truth)
        statistics=[]
        for _ in range(2):
            pieces=[]
            for start in range(0,draws,16):
                cube=multinomial_injection(rng,background,probabilities,min(draws-start,16))
                ll=cube.reshape(len(cube),-1)@basis.T
                pieces.extend(2*(ll.max(axis=1)-ll[:,index]))
            statistics.append(np.array(pieces))
        cut=float(np.quantile(statistics[0],.90,method="higher"))
        recovery=np.mean(statistics[1]<=cut)
        critical=norm.ppf(.975)
        d=1+critical**2/draws
        mid=(recovery+critical**2/(2*draws))/d
        half=critical*np.sqrt(recovery*(1-recovery)/draws+critical**2/(4*draws**2))/d
        observed_at_truth=2*(maximum-profile[index])
        output.append({"unconditioned_injection_parameter_events":truth,"empirical_90_percent_cut":cut,
                       "holdout_coverage":float(recovery),
                       "holdout_wilson_95_interval":[float(mid-half),float(mid+half)],
                       "observed_profile_statistic":float(observed_at_truth),
                       "observed_tail_from_independent_ensemble":
                           float((1+np.count_nonzero(statistics[1]>=observed_at_truth))/(draws+1))})
    return {"best_fit_grid_events":best,"profile_validation":output,
            "profile_parameter_events":parameters.tolist(),"twice_profile_loss":(2*(maximum-profile)).tolist()}


def run(a):
    fine=np.load(a.large)
    coarse=np.load(a.small)
    observed,background,shapes=prepare(fine)
    _,_,coarse_shapes=prepare(coarse)
    if not np.array_equal(fine["observed"],coarse["observed"]):
        raise ValueError("Independent response integrations use different observed selections")
    checks={}
    for name in MODELS:
        fine_n=float(fine[name+"_reconstructed"].sum())
        coarse_n=float(coarse[name+"_reconstructed"].sum())
        checks[name]={"event_count_for_table_flux":fine_n,"event_count_if_earth_track_fraction_one_third":fine_n/3,
                      "independent_response_relative_normalization_change":abs(coarse_n/fine_n-1),
                      "independent_response_l1_normalized_shape_change":float(np.abs(shapes[name]-coarse_shapes[name]).sum())}
    pairs=(("default_co",MODELS[0],MODELS[1]),("radial_co",MODELS[2],MODELS[3]))
    forecast={}
    for label,n1,n2 in pairs:
        def separation(at,templates):
            return np.sqrt(2*conditional_kl(background,templates[n1],templates[n2],at))
        at=np.array([0.,50.,100.,250.,500.,1000.,1500.,2500.])
        values=[float(separation(t,shapes)) for t in at]
        threshold=float(brentq(lambda t:separation(t,shapes)-3,0,25000)) if separation(25000,shapes)>3 else None
        forecast[label]={"input_event_counts":at.tolist(),"conditional_asimov_distances":values,
                         "three_unit_conditional_distance_events":threshold,
                         "independent_response_distance_at_250":float(separation(250,coarse_shapes))}
    checks_photon={}
    modeled_exposure={}
    if a.photon is not None:
        fit=json.loads(a.photon.read_text())["photon_profile"]
        for family,name in zip(("trial_base_xco","trial_radial_xco"),MODELS[2:]):
            row=fit[family]
            counts=checks[name]["event_count_if_earth_track_fraction_one_third"]
            checks_photon[family]={"photon_scenario_multiplier":row["lat_photon_hadronic_multiplier"],
                "expected_track_count":float(counts*row["lat_photon_hadronic_multiplier"]),
                "conditional_photon_delta_deviance_1_track_count_range":
                    (counts*np.array(row["conditional_delta_deviance_1_interval"])).tolist(),
                "conditional_photon_delta_deviance_3p84_track_count_range":
                    (counts*np.array(row["conditional_delta_deviance_3p84_interval"])).tolist()}
        inputs=[row["expected_track_count"] for row in checks_photon.values()]
        for i,label in enumerate(("conventional","radial")):
            p1=conditional_ra(background,shapes[MODELS[2+i]],inputs[i])
            def cost(alt):
                p2=conditional_ra(background,shapes[MODELS[3-i]],alt)
                return float(2*np.sum(background*np.sum(xlogy(p1,p1/p2),axis=1)))
            fit=minimize_scalar(cost,bounds=(0,8*max(inputs)),method="bounded")
            modeled_exposure[label]={"benchmark_signal_count":inputs[i],
                "asimov_distance_with_alternate_strength_profiled":float(np.sqrt(max(0,fit.fun))),
                "same_response_and_signal_background_scaling_for_three_units":
                    float(9/fit.fun) if fit.fun>0 else None}
    output={"analysis_events":int(observed.sum()),"simulation_draws_per_truth_and_panel":a.draws,
            "coverage":{name:calibrate(observed,background,shapes[name],542000+i,a.draws)
                             for i,name in enumerate(MODELS[2:])},
            "shape_forecast":forecast,"response_integration":checks,
            "photon_normalized_conditional_flavor_scenario":checks_photon,
            "conditional_exposure_scenarios":modeled_exposure,
            "scope":"RA groups hold their observed totals fixed. A uniform empirical background plus positive signal "
                    "gives exact multinomial probabilities for each strength. The reported event parameter "
                    "refers to the unconditioned signal model. Track counts use the specified numerical flavor "
                    "scenario. A three-unit Asimov distance is a forecast measure, not a calibrated discovery significance."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"conditional_tracks.json").write_text(json.dumps(output,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(9,3.9),layout="constrained")
    for name,v in forecast.items():
        axes[0].plot(v["input_event_counts"],v["conditional_asimov_distances"],"o-",label=name.replace("_"," "))
    axes[0].axhline(3,color="#555",linewidth=.7)
    axes[0].set(xlabel="Equal unconditioned track events",ylabel="Conditional Asimov distance")
    axes[0].legend(frameon=False)
    for name,v in output["coverage"].items():
        params=v["profile_parameter_events"]
        loss=v["twice_profile_loss"]
        axes[1].plot(params,loss,label=("Conventional" if name.startswith(BASE) else "Radial diffusion"))
    axes[1].set(xlabel="Signal normalization in expected events",ylabel="Observed conditional profile cost",xlim=(0,1500))
    axes[1].legend(frameon=False)
    fig.savefig(a.out/"conditional_tracks.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("small","large","out"):
        p.add_argument(f"--{k}",type=Path,required=True)
    p.add_argument("--photon",type=Path)
    p.add_argument("--draws",type=int,default=160)
    run(p.parse_args())
