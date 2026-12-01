"""Transfer observed photon normalizations into flavor-resolved track scenarios."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import xlogy

from dr2_cycle4_validation import pool
from residual_sky.cycle3_tracks import conditional_ra


FAMILIES=("conventional","radial")


def scales(prior,production):
    if production is None:
        rows=json.loads(prior.read_text())["models"]
        return {family:[rows[label]["LAT"]["lat_photon_hadronic_multiplier"]]*2
                for family,label in zip(FAMILIES,("calibrated_base","calibrated_radial"))}
    rows=json.loads(production.read_text())["results"]["SOURCE"]["fits"]
    out={}
    for family,tag in zip(FAMILIES,("calibrated_base","calibrated_radial")):
        resolution=max(rows[tag],key=int)
        s=rows[tag][resolution]["full"]["scales"]
        out[family]=[s["hadronic_hi"],s["hadronic_h2"]]
    return out


def collect(path,normalization,conf=None):
    data=np.load(path)
    names=tuple(sorted(key.removesuffix("_hi") for key in data if key.endswith("_hi")))
    obs=pool(data["observed"])
    counts=obs.reshape(-1,obs.shape[-1])
    observed=counts.sum(axis=1)
    usable=observed>0
    model={}
    record={}
    for key in names:
        family=key.split("_")[0]
        photons=normalization[family]
        array=sum(x*data[f"{key}_{gas}"] for x,gas in zip(photons,("hi","h2")))
        alt=array.reshape(3,-1).sum(axis=1)
        model[key]=pool(array.sum(axis=0)).reshape(-1,obs.shape[-1])[usable]
        record[key]={"expected_tracks_each_true_energy_decade":alt.tolist(),
                     "expected_tracks_1_1000_TeV":float(alt.sum()),
                     "conditional_LAT_HI_and_H2_scales":photons}
        if conf and family in conf:
            record[key]["photon_profile_scenario"]=conf[family]
    return observed[usable],model,record,counts[usable]


def distance(total,truth,test):
    signal=truth.sum()
    candidate=test.sum()
    real=conditional_ra(total,truth/signal,signal)
    def cost(intensity):
        other=conditional_ra(total,test/candidate,intensity)
        return float(2*np.sum(total*np.sum(xlogy(real,real/other),axis=1)))
    solution=minimize_scalar(cost,bounds=(0,max(signal,candidate)*8),method="bounded")
    if not solution.success:
        raise RuntimeError("Track scenario profile failed")
    return float(np.sqrt(max(0.,solution.fun)))


def profile_stability(total, counts, signal, strengths):
    shape=signal/signal.sum()
    row=shape.sum(axis=1,keepdims=True)
    derivative=(shape-row/shape.shape[1])/total[:,None]
    information=float(shape.shape[1]*np.sum(total[:,None]*derivative**2))
    null=conditional_ra(total,shape,0.)
    costs=[float(-2*np.sum(xlogy(counts,conditional_ra(total,shape,x)/null))) for x in strengths]
    return information,costs


def run(a):
    calibration=scales(a.prior,a.production)
    total,models,rows,counts=collect(a.first,calibration)
    second_total,independent,check,second_counts=collect(a.second,calibration)
    np.testing.assert_array_equal(total,second_total)
    np.testing.assert_array_equal(counts,second_counts)
    strengths=[0.,100.,250.,500.,1000.,2500.]
    for key,fit in rows.items():
        amount=fit["expected_tracks_1_1000_TeV"]
        amount2=check[key]["expected_tracks_1_1000_TeV"]
        fit["independent_integration_fraction_rate_difference"]=abs(amount2/amount-1.)
        p,q=models[key],independent[key]
        fit["independent_integration_shape_L1"]=float(np.abs(p/p.sum()-q/q.sum()).sum())
        opposite="radial" if key=="conventional" else "conventional"
        fit["alternative_transport_profiled_asimov_distance"]=distance(total,p,models[opposite])
        fit["independent_alternative_transport_profiled_asimov_distance"]=distance(total,q,independent[opposite])
        first,cost=profile_stability(total,counts,p,strengths)
        second,other=profile_stability(total,counts,q,strengths)
        fit["conditional_signal_information_at_zero"]=[first,second]
        fit["observed_conditional_profile"]={"expected_tracks":strengths,
            "delta_deviance_from_zero_first_integration":cost,
            "delta_deviance_from_zero_second_integration":other,
            "maximum_independent_kernel_delta_deviance":float(np.max(np.abs(np.subtract(cost,other))))}
    result={"anchor_models":rows,"photon_scaling":calibration,
            "source_of_photon_scaling":"production" if a.production else "earlier five-year tied hadronic profile",
            "scope":"Forecasts use the flavor-resolved Earth muon plus antimuon table and the single "
                    "track effective area. True-energy strata are 1–10, 10–100, and 100–1000 TeV. "
                    "No independent charge efficiency is inferred. Simulated kernels and fixed photons "
                    "are insufficient for a calibrated absolute Galactic diffuse likelihood."}
    if a.ensemble:
        total2,scenarios,example,_=collect(a.ensemble,calibration)
        np.testing.assert_array_equal(total,total2)
        names=("soft_lower","soft_central","soft_upper")
        for variant in names:
            first,second=(family+"_"+variant for family in FAMILIES)
            for key,other in ((first,second),(second,first)):
                example[key]["alternative_transport_profiled_asimov_distance"]=distance(total,scenarios[key],scenarios[other])
        result["high_energy_ensemble"]=example
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"track_photon_scenarios.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.6),layout="constrained")
    for i,(name,row) in enumerate(rows.items()):
        color=("#306c85","#ab633d")[i]
        axes[0].plot(np.arange(3),row["expected_tracks_each_true_energy_decade"],"o-",color=color,label=name.title())
        if "high_energy_ensemble" in result:
            cases=[v["expected_tracks_1_1000_TeV"] for k,v in result["high_energy_ensemble"].items()
                   if k.startswith(name)]
            axes[1].plot(np.arange(3),cases,"o",color=color,label=name.title())
            axes[1].axhline(row["expected_tracks_1_1000_TeV"],ls="--",color=color,linewidth=.8)
    axes[0].set(xlabel="True neutrino energy [TeV]",ylabel="Expected tracks per decade",xticks=np.arange(3),
                xticklabels=["1–10","10–100","100–1000"])
    axes[0].legend(frameon=False)
    if "high_energy_ensemble" in result:
        axes[1].set(xlabel="High-energy softening scenario",ylabel="Expected tracks, 1–1000 TeV",
                    xticks=np.arange(3),xticklabels=["Central","Lower","Upper"])
    else:
        for i,(name,row) in enumerate(rows.items()):
            cost=row["observed_conditional_profile"]
            color=("#306c85","#ab633d")[i]
            for position,variant in enumerate(("first","second")):
                axes[1].plot(strengths,cost[f"delta_deviance_from_zero_{variant}_integration"],
                             color=color,linestyle="--" if position else "-")
        axes[1].set(xlabel="Hypothesized signal tracks",ylabel="Observed conditional deviance from zero")
    fig.savefig(a.out/"track_photon_scenarios.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for item in ("first","second","prior","out"):
        p.add_argument("--"+item,type=Path,required=True)
    p.add_argument("--production",type=Path)
    p.add_argument("--ensemble",type=Path)
    run(p.parse_args())
