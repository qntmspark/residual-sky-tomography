"""Evaluate the LAT hadronic-normalization profile near its actual optimum."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from fermi_cycle2_fit import open_inputs
from residual_sky.identifiability import fit_components


def compute(observation,fold,family):
    y,a,names,*_=open_inputs(observation,fold,family)
    n=y.ravel()
    a=a.reshape(-1,len(names))
    had=a[:,:2].sum(axis=1)
    nonhad=a[:,2:]
    optimum=fit_components(n,np.column_stack((had,nonhad)))
    theta=float(optimum.scale[0])
    cost=optimum.negative_log_likelihood

    def delta(strength):
        result=fit_components(n,nonhad,fixed=strength*had)
        return 2*(result.negative_log_likelihood-cost)

    def interval(level):
        step=max(.03,.1*theta)
        lo=max(0,theta-step)
        while lo>0 and delta(lo)<level:
            step*=2
            lo=max(0,theta-step)
        lower=brentq(lambda x:delta(x)-level,lo,theta,xtol=1e-9) if delta(lo)>level else 0.
        step=max(.03,.1*theta)
        upper=theta+step
        while delta(upper)<level:
            step*=2
            upper=theta+step
        return [lower,brentq(lambda x:delta(x)-level,theta,upper,xtol=1e-9)]

    return {"lat_photon_hadronic_multiplier":theta,
            "conditional_delta_deviance_1_interval":interval(1.),
            "conditional_delta_deviance_3p84_interval":interval(3.84)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("observation","fold","out"):
        p.add_argument(f"--{name}",type=Path,required=True)
    p.add_argument("--families", nargs="+", default=("trial_base_xco","trial_radial_xco"))
    a=p.parse_args()
    profile={name:compute(a.observation,a.fold,name) for name in a.families}
    a.out.parent.mkdir(exist_ok=True,parents=True)
    a.out.write_text(json.dumps({"photon_profile":profile,
        "scope":"Profile statistical intervals conditional on the released data, fixed model shapes and grouped source treatment."},
        indent=2)+"\n")


if __name__=="__main__":
    main()
