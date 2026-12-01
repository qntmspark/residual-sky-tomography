"""Calibrate positive cross-epoch graph tails on simulated independent observations."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from graph_cycle3_epochs import OPERATORS, cross_values, epoch_fit, graph_bank, grouping


def simulate(seed, draws, epochs, operators):
    rng=np.random.default_rng(seed)
    samples=[]
    for _ in range(draws):
        values=[]
        for solver,start,_,mean,root,_,design in epochs:
            counts=rng.poisson(mean)
            fit=solver.fit(counts.ravel(),start)
            values.append(grouping(counts-design@fit.scale)/root)
        samples.append(cross_values(values,operators))
    return np.array(samples)


def run(a):
    names=("calibrated_base","calibrated_radial")
    result={"calibration_draws":a.calibration, "independent_evaluation_draws":a.evaluation,
            "seed":432290621,"independent_rng_blocks_per_phase":2,
            "observables":["pixel_product",*OPERATORS],"models":{},
            "scope":"One-sided positive cross-power tails relative to independent Poisson data at each "
                    "fitted epoch mean. Each draw refits both epochs with gas amplitudes in four bands. "
                    "Calibration draws define centering and scales. Independent evaluation draws compare a "
                    "maximum over the twelve energy-statistic cells within each physical family. Rank tails "
                    "are conditional on the fitted foreground and are limited by the finite evaluation sample."}
    seeds=iter(np.random.SeedSequence(result["seed"]).spawn(4*len(names)))
    arrays={}
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        tasks={}
        for name in names:
            epochs=[epoch_fit(directory/f"{name}_full.fits") for directory in (a.early,a.late)]
            np.testing.assert_array_equal(epochs[0][-2],epochs[1][-2])
            tags,bank=graph_bank(a.graphs,{"retained":epochs[0][-2]})
            operators=[bank["retained"][tags.index(key)] for key in OPERATORS]
            observed=cross_values([grouping(y-expected)/root
                                   for _,_,y,expected,root,_,_ in epochs],operators)
            phases=[]
            for draws in (a.calibration,a.evaluation):
                blocks=(draws//2, draws-draws//2)
                phases.append([pool.submit(simulate,next(seeds),size,epochs,operators) for size in blocks if size>0])
            tasks[name]=(observed,*phases)
        for name,(observed,train,validate) in tasks.items():
            calibration=np.concatenate([work.result() for work in train])
            evaluation=np.concatenate([work.result() for work in validate])
            centre=calibration.mean(axis=0)
            scale=calibration.std(axis=0,ddof=1)
            standardized=(observed-centre)/scale
            maximum=((evaluation-centre)/scale).max(axis=(1,2))
            exceedance=int(np.count_nonzero(maximum>=standardized.max()))
            exceedance_each=np.count_nonzero(evaluation>=observed,axis=0)
            result["models"][name]={"observed_cross_power":observed.tolist(),
                "calibration_reference_standardized":standardized.tolist(),
                "maximum_positive_cross_power_exceedances":exceedance,
                "conditional_max_statistic_p_rank":(1+exceedance)/(1+a.evaluation),
                "pointwise_exceedances":exceedance_each.tolist(),
                "conditional_pointwise_p_rank":((1+exceedance_each)/(1+a.evaluation)).tolist()}
            arrays[f"{name}_calibration"]=calibration
            arrays[f"{name}_evaluation"]=evaluation
            print(name,exceedance,flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"cross_epoch_tails.json").write_text(json.dumps(result,indent=2)+"\n")
    np.savez_compressed(a.out/"cross_epoch_simulation_draws.npz",**arrays)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("early","late","graphs","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--calibration",type=int,default=64)
    p.add_argument("--evaluation",type=int,default=128)
    p.add_argument("--workers",type=int,default=8)
    a=p.parse_args()
    if a.calibration<2 or a.evaluation<1:
        p.error("Use at least two calibration draws and one evaluation draw")
    run(a)
