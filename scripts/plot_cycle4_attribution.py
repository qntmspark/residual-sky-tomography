"""Plot the controlled particle-grid comparison and observed nuisance sensitivity."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    return json.loads(path.read_text())


def run(a):
    crossed=read(a.factorial)["paired_transport_delta_deviance"]
    profiled=read(a.profile)["results"]
    fig,(first,second)=plt.subplots(1,2,figsize=(9.5,4.2),layout="constrained")
    scenarios=("released","original")
    tests=("const_common","radco_common","const_matched","radco_matched")
    colors=("#2a6878","#ad6343","#63834c")
    for i,(origin,color) in enumerate(zip(scenarios,colors)):
        y=np.arange(4)+(i-.5)*.22
        first.scatter([crossed[f"{origin}_{c}"]["full"] for c in tests],y,color=color,
                      s=28,label=origin.capitalize())
        first.scatter([crossed[f"{origin}_{c}"]["masked"] for c in tests],y,facecolors="none",
                      edgecolors=color,s=28)
    first.set(yticks=np.arange(4),yticklabels=["Constant CO, common leptons","Radial CO, common leptons",
                   "Constant CO, matched leptons","Radial CO, matched leptons"],
              xlabel="Radial minus conventional deviance",title="Controlled factorial")
    first.axvline(0,ls=":",color="#394551")
    first.legend(frameon=False,fontsize=8,title="Grid provenance",title_fontsize=8)
    levels=("nominal","physical_mixture","gas_and_spectral")
    for i,(kind,color) in enumerate(zip(profiled,colors)):
        values=[profiled[kind]["full"]["contrasts"][label] for label in levels]
        lo=[profiled[kind]["retained"]["contrasts"][label] for label in levels]
        second.plot(np.arange(3),values,"o-",color=color,label=kind.capitalize())
        second.plot(np.arange(3),lo,"o--",color=color,mfc="white")
    second.set(xticks=np.arange(3),xticklabels=["Nominal","CO and lepton\nshape mixture","Gas amplitudes\nin four bands"],
               ylabel="Radial minus conventional deviance",title="Observed nuisance profile")
    second.axhline(0,ls=":",color="#394551")
    second.legend(frameon=False,fontsize=8)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(a.out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("factorial","profile","out"):
        p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
