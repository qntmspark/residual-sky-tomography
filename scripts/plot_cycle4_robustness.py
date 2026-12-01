"""Plot the LAT selection and angular-refinement evidence available in the archive."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


FAMILIES={"calibrated":"#287180","original":"#b7633d","released":"#5b7751"}
STAGES=("source_epoch_control","psf_resolution_control","selection_resolution_control",
        "source_intermediate_calibrated","source_fine_calibrated","production")


def run(args):
    views={}
    for stage in STAGES:
        path=args.results/stage/"production_likelihood.json"
        if not path.is_file():
            continue
        archive=json.loads(path.read_text())["results"]
        for selection,row in archive.items():
            if "contrasts" not in row:
                continue
            for family,regions in row["contrasts"].items():
                by_resolution=views.setdefault(selection,{}).setdefault(family,{})
                if "delta" in regions["full"]:
                    level=int(next(iter(row["fits"][family+"_base"])))
                    by_resolution[level]={k:v["delta"] for k,v in regions.items() if "delta" in v}
                else:
                    for level in (512,1024):
                        by_resolution[level]={k:v[f"nside{level}"] for k,v in regions.items() if f"nside{level}" in v}
    selected=[(sel,views[sel]) for sel in ("SOURCE","early","late","PSF0","PSF1","PSF2","PSF3","PSF_joint","CLEAN")
              if sel in views]
    region_names=("full","retained","no_center","west","inner","east","off_plane")
    fig,axes=plt.subplots(1,2,figsize=(8.8,4.45),layout="constrained",gridspec_kw={"width_ratios":[1.25,1]})
    levels={64:("o",.65),512:("s",.82),1024:("D",1.)}
    for i,(sel,record) in enumerate(selected):
        for family,results in record.items():
            offset=.20*(list(FAMILIES).index(family)-1)
            for level,result in results.items():
                marker,opacity=levels[level]
                axes[0].scatter(result["full"],i+offset,marker=marker,s=25,alpha=opacity,color=FAMILIES[family])
            if 512 in results and 1024 in results:
                axes[0].plot([results[512]["full"],results[1024]["full"]],[i+offset]*2,
                             color=FAMILIES[family],lw=.8)
    for level,report in views["SOURCE"]["calibrated"].items():
        marker,opacity=levels[level]
        for j,region in enumerate(region_names):
            if region in report:
                axes[1].scatter(report[region],j,marker=marker,s=25,alpha=opacity,color=FAMILIES["calibrated"])
    for ax in axes:
        ax.axvline(0.,color="#555b60",lw=.75)
        ax.invert_yaxis()
        ax.set_xlabel("Radial minus conventional deviance")
        ax.grid(axis="y",color="#d7dada",lw=.55)
        ax.set_axisbelow(True)
    axes[0].set(yticks=np.arange(len(selected)),yticklabels=[k.replace("_"," ") for k,_ in selected],
                title="Observing selections")
    if any(len(record)>1 for _,record in selected):
        axes[0].set_xscale("symlog",linthresh=160.)
    axes[1].set(yticks=np.arange(len(region_names)),
                yticklabels=["Full","Source-retained","Centre excluded","West","Central longitude","East","Off plane"],
                title="Five-year calibrated pair")
    actual=sorted({level for _,cases in selected for item in cases.values() for level in item})
    legend=[Line2D([],[],color="#333f43",marker=levels[k][0],linestyle="none",label=f"Level {k}") for k in actual]
    included={k for _,cases in selected for k in cases}
    if len(included)>1:
        legend.extend(Line2D([],[],color=color,lw=2,label=case.title()) for case,color in FAMILIES.items()
                      if case in included)
    axes[0].legend(handles=legend,loc="lower left",bbox_to_anchor=(0.,-.37),frameon=False,ncols=3,fontsize=7.8)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
