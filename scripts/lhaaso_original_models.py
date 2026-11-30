"""Project the original high-energy HERMES models through the public WCDA mask."""
import argparse
import json
from pathlib import Path
import tarfile

from astropy import units as u
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from hermes_lhaaso import fit_scale, sky_weights


CASES=("base_public_input","radial_published_parameters")


def run(physical, archival, mask_path, out):
    out.mkdir(exist_ok=True,parents=True)
    with tarfile.open(mask_path,"r:*") as archive:
        mask=np.loadtxt(archive.extractfile("anc/Mask.txt"))
    weights,coverage=sky_weights(mask,16,256)
    table=pd.read_csv(archival/"lhaaso_wcda_spectrum.csv")
    results={"mask_circles":len(mask),"sky_coverage":coverage,"models":{},
             "qualification":"Original attenuated hadronic intensity only, evaluated at WCDA effective energies above 1 TeV. Geometric masks on NSIDE 16 models, no WCDA exposure weighting, energy migration, source-population component or collaboration covariance."}
    fig,axs=plt.subplots(1,2,figsize=(8.8,3.8),layout="constrained")
    spectra=[]
    for name in CASES:
        with fits.open(physical/f"{name}_high_gamma.fits",checksum=True) as h:
            axis=(np.array([x.header["ENERGY"] for x in h[1:]])*u.J).to_value(u.TeV)
            maps=np.stack([x.data.field(0) for x in h[1:]]).astype(float)
        results["models"][name]={}
        for region,w in weights.items():
            observed=table[(table.region==region)&(table.mean_energy_TeV>=1)&
                           (table.mean_energy_TeV<=axis[-1])]
            e=observed.mean_energy_TeV.to_numpy()
            all_e=maps@w*.1
            prediction=np.exp(np.interp(np.log(e),np.log(axis),np.log(all_e)))
            results["models"][name][region]={str(rho):fit_scale(observed,prediction,rho)
                                             for rho in (0.,.5,1.)}
            spectra.append(pd.DataFrame({"case":name,"region":region,"energy_TeV":e,
                                         "predicted_hadronic_flux":prediction}))
            ax=axs[0 if region=="inner" else 1]
            ax.plot(e,prediction*e**2,label=name.replace("_"," "))
    for ax,(region,small) in zip(axs,table.groupby("region",sort=False)):
        small=small[small.mean_energy_TeV>=1]
        e=small.mean_energy_TeV.to_numpy()
        yerr=np.array([np.hypot(small[s],small.systematic_error)*e**2 for s in
                       ("stat_error_lower","stat_error_upper")])
        ax.errorbar(e,small.flux*e**2,yerr=yerr,fmt=".k",label="WCDA")
        ax.set(xscale="log",yscale="log",title=region.capitalize()+" Galactic plane",
               xlabel="Energy [TeV]")
    axs[0].set_ylabel(r"$E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axs[0].legend(fontsize=7,frameon=False)
    fig.savefig(out/"lhaaso_original_models.pdf")
    pd.concat(spectra).to_csv(out/"lhaaso_original_models.csv",index=False)
    (out/"lhaaso_original_models.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("physical","archival","mask","out"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    a=parser.parse_args()
    run(a.physical,a.archival,a.mask,a.out)
