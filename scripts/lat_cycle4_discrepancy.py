"""Test transport contrasts under constrained foreground-discrepancy scenarios."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from lat_cycle3_transport_uncertainty import PAIRS, designs
from residual_sky.cycle3_stats import PoissonDesign


SCENARIOS=("co_and_gas","lepton_and_sources","response","combined")
SPECTRAL=np.linspace(-1.,1.,16)[:,None,None]


def smooth_gas(rng,scale,sigma):
    field=gaussian_filter(rng.normal(size=(24,180)),sigma,mode="reflect")
    return np.clip(field/field.std()*scale,-2.5*scale,2.5*scale)


def unresolved(rng, gas, expected):
    """Positive disk population with Poisson counts and a truncated luminosity tail."""
    objects=rng.poisson(44)
    template=gaussian_filter(gas[:8].sum(axis=0),(1.,5.))
    locations=rng.choice(template.size,objects,p=template.ravel()/template.sum())
    # Differential dN/dL proportional to L**-1.7 with finite upper luminosity.
    luminosity=(.025**(-.7)+rng.random(objects)*(1.-.025**(-.7)))**(-1/.7)
    counts=np.bincount(locations,weights=luminosity,minlength=template.size).reshape(template.shape)
    source=np.empty_like(gas)
    for i in range(len(gas)):
        spatial=gaussian_filter(counts,.38+.75*np.exp(-i/5))
        source[i]=spatial/max(spatial.sum(),1e-12)
    spectrum=gas.sum(axis=(1,2))*np.exp(rng.uniform(-.25,.25)*SPECTRAL.ravel())
    source*=spectrum[:,None,None]/max(spectrum.sum(),1e-12)
    return expected*source


def alternate_world(rng, base, co, ic, source_cubes, flags):
    altered=base.copy()
    if "co_and_gas" in flags:
        mix=rng.uniform(0,.80)
        norm=altered[1].sum()/co.sum()
        altered[1]=(1.-mix)*altered[1]+mix*co*norm
        for i,rms in ((0,.07),(1,.12)):
            bet=rng.uniform(-.12,.12)
            field=smooth_gas(rng,rms,rng.uniform(.8,2.5))
            altered[i]*=np.exp(SPECTRAL*bet+field)
    if "lepton_and_sources" in flags:
        mix=rng.uniform(0,.8)
        if altered[2].sum()>0:
            altered[2]=(1.-mix)*altered[2]+mix*ic*(altered[2].sum()/ic.sum())
        group=altered[6]
        source_shift=sum(cube*rng.uniform(-.2,.4) for cube in source_cubes)
        altered[6]=np.maximum(group+source_shift,0.)
        altered[6]+=unresolved(rng,altered[0]+altered[1],rng.uniform(.03,.12)*altered[:2].sum())
    total=altered.sum(axis=0)
    if "response" in flags:
        exposure=1.+rng.uniform(-.025,.025)+rng.uniform(-.04,.04)*SPECTRAL
        width=rng.uniform(0,.40)
        total=gaussian_filter1d(total,width,axis=1,mode="nearest")*exposure
    if not np.all(np.isfinite(total)&(total>0)):
        raise ValueError("Nonpositive scenario mean")
    return total


def job(a, scenario, generating, observed, frames, alternatives):
    name=("released_radial" if generating==1 else "calibrated_radial")+"_"+scenario
    lookup=SCENARIOS.index(scenario)
    rng=np.random.default_rng(402605+20*generating+lookup)
    solvers=[PoissonDesign(x) for x in frames]
    anchors=[m.fit(observed) for m in solvers]
    base=(frames[generating]*anchors[generating].scale).T.reshape(-1,16,24,180)
    flags=(SCENARIOS[:-1] if scenario=="combined" else (scenario,))
    raw=[]
    for _ in range(a.draws):
        mu=alternate_world(rng,base,*alternatives,flags).ravel()
        draw=rng.poisson(mu)
        result=np.array([m.fit(draw,anchor.scale).deviance for m,anchor in zip(solvers,anchors)]).reshape(3,2)
        dif=result[:,1]-result[:,0]
        raw.append(np.r_[dif,dif[2]-dif[1]])
    print(name,flush=True)
    return name,np.array(raw)


def run(a):
    n,frames=designs(a)
    fit=[PoissonDesign(x).fit(n) for x in frames]
    delta=np.diff(np.array([f.deviance for f in fit]).reshape(3,2),axis=1).ravel()
    observed=float(delta[2]-delta[1])
    with fits.open(a.alt_atlas) as h:
        ic=h["DESIGN"].data[2].astype(float)
    co=fits.getdata(a.fold/"original_radial_h2_const/prediction.fits").astype(float)
    sources=[fits.getdata(a.bright/f"source_{j:02d}"/"prediction.fits").astype(float) for j in range(8)]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        tasks=[pool.submit(job,a,scenario,world,n,frames,(co,ic,sources))
               for scenario in SCENARIOS for world in (1,5)]
    trials=dict(task.result() for task in tasks)
    result={"observed_transport_contrasts":dict(zip(PAIRS,delta.tolist())),
            "observed_calibration_shift":observed,"trials_per_scenario":a.draws,
            "scenarios":{},"scope":"Positive generating means based on the same two-year response. "
            "Uncertainty scenarios describe plausible magnitudes, without an estimated frequency in the Galaxy. "
            "The alternate CO is an actual folded original-radial constant conversion shape. "
            "The lepton template uses the released radial inverse-Compton response. "
            "Correlated gas modulation and response smoothing are count-space approximations."}
    for label,data in trials.items():
        limits=np.quantile(data,[.025,.5,.975],axis=0).T
        result["scenarios"][label]={"shift_quantiles":limits[-1].tolist(),
            "all_contrast_quantiles":dict(zip(PAIRS,limits[:3].tolist())),
            "fraction_shift_at_least_as_negative_as_observed":float(np.mean(data[:,-1]<=observed)),
            "flip_fraction":float(np.mean(np.sign(data[:,1])!=np.sign(data[:,2])))}
    a.out.mkdir(exist_ok=True,parents=True)
    (a.out/"foreground_worlds.json").write_text(json.dumps(result,indent=2)+"\n")
    np.savez_compressed(a.out/"foreground_worlds.npz",**trials)
    fig,ax=plt.subplots(figsize=(8.3,4.5),layout="constrained")
    for i,(key,row) in enumerate(result["scenarios"].items()):
        lo,mid,hi=row["shift_quantiles"]
        ax.errorbar(mid,i,xerr=[[mid-lo],[hi-mid]],fmt="o",color="#246775" if i%2==0 else "#a85f39",
                    capsize=2)
    ax.axvline(observed,color="#333333",ls="--",label="Observed")
    ax.set(yticks=np.arange(len(trials)),yticklabels=[k.replace("_"," ") for k in trials],
           xlabel="Shift in radial-minus-conventional deviance after local CR recalibration")
    ax.legend(frameon=False)
    fig.savefig(a.out/"foreground_worlds.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for f in ("atlas","fold","alt-atlas","bright","out"):
        p.add_argument("--"+f,type=Path,required=True)
    p.add_argument("--draws",type=int,default=96)
    p.add_argument("--workers",type=int,default=2)
    run(p.parse_args())
