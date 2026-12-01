"""Compare local DRAGON2 all-nuclei spectra with the published LHAASO knee shape."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cr_observation_check import local, measure_grid, rebin, sha


REFERENCE="https://doi.org/10.1103/PhysRevLett.132.131002"
KNEE_PEV=3.67
SPECTRAL_INDICES=(-2.7413,-3.128)
SMOOTHNESS=4.2


def broken_power_law(energy):
    low,high=SPECTRAL_INDICES
    return energy**low*(1+(energy/KNEE_PEV)**SMOOTHNESS)**((high-low)/SMOOTHNESS)


def slopes(e, y):
    out=[]
    for window in ((.5,2.),(5.,10.)):
        keep=(e>=window[0])&(e<=window[1])
        out.append(float(np.polyfit(np.log(e[keep]),np.log(y[keep]),1)[0]))
    return out


def run(a):
    models={name:a.anchors/f"{name}/output/model.fits.gz" for name in ("conventional","radial")}
    models.update({folder.name:folder/"output/model.fits.gz" for folder in sorted(a.ensemble.iterdir())
                   if folder.is_dir() and (folder/"output/model.fits.gz").is_file()})
    e=np.unique(np.r_[np.geomspace(.3,20.,96),1.,3.])
    pivot=np.flatnonzero(e==1.)[0]
    at_three=np.flatnonzero(e==3.)[0]
    observed=broken_power_law(e)
    output={"publication":REFERENCE,"energy_PeV":e.tolist(),
            "published_all_particle_fit_normalized_at_1_PeV":(observed/observed[pivot]).tolist(),
            "published_shape_parameters":{"knee_PeV":KNEE_PEV,"asymptotic_indices":SPECTRAL_INDICES,
                                           "transition_sharpness":SMOOTHNESS},
            "fitted_interval_slopes":slopes(e,observed),
            "published_fractional_mean_log_mass_change_0p3_to_3_PeV":-.24,
            "models":{},
            "scope":"Compare shapes normalized at 1 PeV to the published all-particle spectrum fit. "
                    "Sum propagated positive-charge nuclei in total kinetic energy, omitting leptons and antinuclei. "
                    "The mean logarithmic mass change uses the value stated in the article. "
                    "The published fitted curve is a reference model. This is an independent high-energy shape check."}
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.8),layout="constrained")
    for name,path in models.items():
        grid=measure_grid(path)
        candidates=sorted((z,m) for z,m in grid[3] if z>0 and m>0)
        spectra={(z,m):local(grid,z,m) for z,m in candidates}
        isotope=[item for item in candidates if np.any(spectra[item]>0)]
        species=np.array([rebin(grid[0],spectra[z,m],e*1e6/m)/m for z,m in isotope])
        if not np.all(np.isfinite(species)):
            raise ValueError(f"Model lacks support in the all-particle comparison: {path}")
        total=species.sum(axis=0)
        average=np.log([m for _,m in isotope])@species/total
        shape=total/total[pivot]
        ratio=shape/(observed/observed[pivot])
        change=average[at_three]/average[0]-1.
        indices=slopes(e,total)
        output["models"][name]={"density_sha256":sha(path),"nuclei_Z_A":isotope,
            "absent_nuclei_Z_A":[item for item in candidates if item not in isotope],
            "flux_ratio_to_published_shape_at_1_PeV_normalization":ratio.tolist(),
            "conditional_rms_log_shape_mismatch":float(np.sqrt(np.mean(np.log(ratio)**2))),
            "finite_interval_spectral_slopes":indices,
            "mean_log_mass":average.tolist(),"fractional_mean_log_mass_change_0p3_to_3_PeV":float(change)}
        family=name.split("_")[0]
        strong=name==family
        color={"conventional":"#246b78","radial":"#a75737"}[family]
        for ax,y in zip(axes,(ratio,average)):
            ax.plot(e,y,color=color,alpha=1. if strong else .35,lw=1.25 if strong else .75,
                    label=family.title() if strong else None)
    axes[0].axhline(1.,color="#474847",linewidth=.7)
    axes[0].set_ylabel("Flux / published shape at common normalization")
    axes[1].set_ylabel(r"Predicted $\langle\ln A\rangle$")
    for ax in axes:
        ax.axvline(KNEE_PEV,color="#474847",linewidth=.7,ls="--")
        ax.set(xscale="log",xlabel="Kinetic energy per particle [PeV]")
    axes[0].legend(frameon=False)
    a.out.mkdir(parents=True,exist_ok=True)
    fig.savefig(a.out/"nuclear_knee_shape.pdf")
    (a.out/"nuclear_knee_shape.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("anchors","ensemble","out"):
        p.add_argument("--"+field,type=Path,required=True)
    run(p.parse_args())
