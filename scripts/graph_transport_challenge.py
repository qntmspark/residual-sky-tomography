"""Test graph scores on independently propagated and LAT-folded hadronic models."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import load_npz

from graph_cycle2 import COMPONENTS
from residual_sky.graph_methods import graph_ridge
from residual_sky.identifiability import nuisance_basis, perpendicular


DEVELOPMENT=("trial_base_halo_low","trial_radial_diffusion_low")
HELD_OUT=("trial_base_lorimer","trial_radial_slope_high")


def regroup(cube):
    return np.asarray(cube,dtype=float).reshape(4,4,4320).sum(axis=1)


def response(atlas, folded):
    with fits.open(atlas) as h:
        components=np.stack([regroup(h[key.upper()].data) for key in COMPONENTS])
        baseline=regroup(h["PREDICTION"].data)
    np.testing.assert_allclose(baseline,components.sum(axis=0),rtol=2e-6,atol=2e-6)
    alternatives={}
    for model in (*DEVELOPMENT,*HELD_OUT):
        maps=[]
        for i,channel in enumerate(("hadronic_hi","hadronic_h2")):
            pred=regroup(fits.getdata(folded/f"{model}_{channel}"/"prediction.fits"))
            maps.append(pred*(components[i].sum()/pred.sum()))
        additions=np.stack(maps)
        alternatives[model]=np.concatenate((additions,components[2:]))
    return components,alternatives,baseline


def method_vectors(templates, baseline, basis, graphs):
    weight=np.sqrt(baseline.ravel())
    maps=templates.reshape(len(templates),4,-1)
    banks={"matched":maps}
    for name in ("angular","joint_gas"):
        graph=load_npz(graphs/f"graph_{name}.npz")
        banks[name]=graph_ridge(graph,maps,.7)
    for name in sorted(p.stem.removeprefix("graph_") for p in graphs.glob("graph_shift_*.npz")):
        banks[name]=graph_ridge(load_npz(graphs/f"graph_{name}.npz"),maps,.7)
    result={}
    for name,bank in banks.items():
        projected=perpendicular(bank.reshape(len(bank),-1)/weight,basis)
        result[name]=projected/np.linalg.norm(projected,axis=1)[:,None]
    return result


def simulate(components, baseline, methods, size, seed):
    rng=np.random.default_rng(seed)
    energy=np.log(np.array([5.62,17.78,56.2,177.8])/10)
    result={name:[] for name in methods}
    for start in range(0,size,24):
        n=min(size-start,24)
        scale=np.exp(rng.normal(0,.06,(n,8)))
        tilt=rng.normal(0,.035,(n,8))
        nuisance=scale[:,:,None]*np.exp(tilt[:,:,None]*energy[None,None,:])
        mean=np.einsum("nke,kep->nep",nuisance,components)
        whitened=((rng.poisson(mean)-baseline)/np.sqrt(baseline)).reshape(n,-1)
        for name,vectors in methods.items():
            result[name].append(np.abs(whitened@vectors.T))
    return {name:np.concatenate(blocks) for name,blocks in result.items()}


def analyze(atlas,folded,graphs,out):
    components,alternatives,baseline=response(atlas,folded)
    width=np.sqrt(baseline.ravel())
    derivative=components.reshape(len(components),-1).T/width[:,None]
    loge=np.repeat(np.log(np.array([5.62,17.78,56.2,177.8])/10),4320)
    basis=nuisance_basis(np.column_stack((derivative,derivative*loge[:,None])))
    training=np.stack([alternatives[key].sum(axis=0)-baseline for key in DEVELOPMENT])
    banks=method_vectors(training,baseline,basis,graphs)
    null=simulate(components,baseline,banks,400,56120)
    eval_names=["null",*HELD_OUT]
    eval_cases=[components,*[alternatives[name] for name in HELD_OUT]]
    simulations={name:simulate(case,baseline,banks,480,56180+i)
                 for i,(name,case) in enumerate(zip(eval_names,eval_cases))}
    evidence={"training_alternatives":DEVELOPMENT,"held_out_alternatives":HELD_OUT,
              "null_calibration_realizations":400,"realizations_per_test_family":480,
              "evidence_type":"Conditional simulation with physically propagated and LAT-folded hadronic alternatives",
              "qualification":"Fixed training and held-out DRAGON2 variants. Each replicate varies foreground scales and slopes and draws new counts. Hadronic template normalizations match the fitted baseline; nonhadronic components share the same baseline. Model-level generalization is limited by the number of configurations.",
              "methods":{}}
    detected={}
    for name,scores in null.items():
        limit=float(np.quantile(scores.max(axis=1),.95,method="higher"))
        result={}
        for i,case in enumerate(eval_names):
            q=simulations[case][name]
            accept=q.max(axis=1)>limit
            double={"rejection_fraction":float(accept.mean())}
            if i:
                double["correct_characterization_fraction"]=float(np.mean(accept&(q.argmax(axis=1)==i-1)))
            result[case]=double
            detected[(name,case)]=accept
        evidence["methods"][name]={"score_limit":limit,"test_sets":result}
    evidence["paired_joint_gas_minus_matched"]={}
    for case in eval_names:
        difference=detected[("joint_gas",case)].astype(float)-detected[("matched",case)]
        d=float(difference.mean())
        half=float(1.96*difference.std(ddof=1)/np.sqrt(len(difference)))
        evidence["paired_joint_gas_minus_matched"][case]={"difference":d,"interval95":[d-half,d+half]}
    out.mkdir(parents=True,exist_ok=True)
    (out/"transport_graph_challenge.json").write_text(json.dumps(evidence,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(7.1,3.6),layout="constrained")
    positions=np.arange(len(eval_names))
    for off,name,color in ((-.24,"matched","#3e6180"),(0.,"angular","#a68340"),(.24,"joint_gas","#437b63")):
        d=evidence["methods"][name]["test_sets"]
        ax.bar(positions+off,[d[case]["rejection_fraction"] for case in eval_names],
               width=.21,label=name.replace("_"," "),color=color)
    ax.set_xticks(positions,["Null","Lorimer sources","Steeper radial gradient"])
    ax.set(ylabel="Held-out rejection fraction",ylim=(0,1))
    ax.axhline(.05,linewidth=.8,color="black",linestyle=":")
    ax.legend(frameon=False,ncols=3)
    fig.savefig(out/"transport_graph_challenge.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("atlas","folded","graphs","out"):
        p.add_argument(f"--{name}",type=Path,required=True)
    a=p.parse_args()
    analyze(a.atlas,a.folded,a.graphs,a.out)
