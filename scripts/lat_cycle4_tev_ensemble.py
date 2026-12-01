"""Project the six attenuated HERMES nuclear scenarios onto the two published TeV masks."""

import argparse
import hashlib
import json
from pathlib import Path
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cycle3_calibrated_consistency import photons
from hermes_lhaaso import fit_scale, sky_weights
from lhaaso_cycle3_km2a import bin_average, read_map


def project(region, observed, energy, sky, weights, instrument, leptons):
    report=photons(observed,sky,weights,energy,instrument,leptons)
    effective=np.asarray(report["energy_TeV"])
    frame=observed[observed.mean_energy_TeV.isin(effective)]
    # Approximate the upper emissivity change by a gradual rise to 20% at 10 TeV.
    # The bound is motivated by the literature comparison, while the ramp is a scenario.
    scale=1.+.2*np.clip(np.log10(effective),0.,1.)
    report["hadronic_emissivity_sensitivity"]={
        "reference":"https://doi.org/10.1088/1475-7516/2025/09/041",
        "upper_scenario_to_AAfrag_ratio":scale.tolist(),
        "conditional_upper_scenario_fit":fit_scale(
            frame,np.asarray(report["hadronic_intensity_per_TeV_cm2_s_sr"])*scale,.5)}
    if instrument=="KM2A":
        low=10**observed.log10_rec_energy_min_TeV
        high=10**observed.log10_rec_energy_max_TeV
        keep=(low>=energy[0]) & (high<=energy[-1])
        if keep.any():
            spectrum=sky@weights*.1
            values=np.array([bin_average(lo,hi,energy,spectrum) for lo,hi in zip(low[keep],high[keep])])
            report["reconstructed_top_hat_sensitivity"]={
                "observed_region":region,
                "energy_TeV":observed.loc[keep,"mean_energy_TeV"].tolist(),
                "conditional_fit":fit_scale(observed.loc[keep],values,.5)}
    return report


def run(a):
    archives={"WCDA":(a.wcda,"anc/Mask.txt"),"KM2A":(a.km2a,"anc/mask.txt")}
    geometry, observed = {}, {}
    for instrument,(archive,member) in archives.items():
        with tarfile.open(archive) as tar:
            body=tar.extractfile(member).read()
        geometry[instrument]={"published_mask_sha256":hashlib.sha256(body).hexdigest(),
                              "native":{}, "circles":np.loadtxt(body.splitlines())}
        obs=pd.read_csv(a.tables/f"lhaaso_{instrument.lower()}_spectrum.csv")
        observed[instrument]={key:rows for key,rows in obs.groupby("region")}
    leptons=pd.read_csv(a.tables/"lhaaso_hermes_comparison.csv").query("model == 'base_min'")
    models={name: a.prior/f"refined_high_{name}" for name in ("conventional","radial")}
    models.update({p.name:p for p in sorted(a.ensemble.iterdir()) if p.is_dir()})
    output={"observed":{inst:{region:frame[["mean_energy_TeV","flux","stat_error_lower",
                                           "stat_error_upper","systematic_error"]].to_dict(orient="list")
                             for region,frame in subsets.items()} for inst,subsets in observed.items()},
            "models":{},
            "scope":"Forward intensity scenarios with independent nuclear injections, p and He, fixed AAfrag, "
                    "and attenuated photons. The separate WCDA and KM2A values use equal solid angle and their "
                    "published effective energies. KM2A top-hat weighting is a sensitivity calculation over "
                    "reconstructed energy bins. The upper emissivity scenario bounds a modeled cross-section change "
                    "without regenerating differential interaction yields. The curves lack survey migration and cross-survey covariance."}
    for name,folder in models.items():
        recipe=json.loads((folder/"emission_summary.json").read_text())
        if not recipe["attenuate_hadronic_gamma"] or recipe["cross_section"]!="aafrag":
            raise ValueError(f"Unexpected high-energy HERMES recipe: {name}")
        energy,hi,nside=read_map(folder/"hadronic_hi_energy_cube.fits")
        alternate,h2,other=read_map(folder/"hadronic_h2_energy_cube.fits")
        np.testing.assert_allclose(energy,alternate,rtol=1e-9)
        if nside!=other:
            raise ValueError(f"Non-matching atomic and molecular pixels: {name}")
        result={"nside":nside,"density_sha256":recipe["input_density_sha256"], "survey":{}}
        for instrument,masks in geometry.items():
            if nside not in masks["native"]:
                masks["native"][nside]=sky_weights(masks["circles"],nside,512)
            weight,coverage=masks["native"][nside]
            result["survey"][instrument]={"mask_coverage":coverage,"mask_sha256":masks["published_mask_sha256"]}
            result["survey"][instrument]["regions"]={
                region:project(region,frame,energy,hi+h2,weight[region],instrument,leptons)
                for region,frame in observed[instrument].items()}
        output["models"][name]=result
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"tev_nuclear_scenarios.json").write_text(json.dumps(output,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(8.6,3.7),layout="constrained",sharey=True)
    colors={"conventional":"#246b78","radial":"#a75737"}
    for region,ax in zip(("inner","outer"),axes):
        for inst,marker in (("WCDA","o"),("KM2A","s")):
            frame=observed[inst][region]
            e=frame.mean_energy_TeV.to_numpy()
            y=frame.flux.to_numpy()
            sys=frame.systematic_error.to_numpy()
            stat=np.vstack((frame.stat_error_lower,frame.stat_error_upper))
            ax.errorbar(e,e**2*y,yerr=e**2*np.hypot(stat,sys),fmt=marker,ms=3,
                        color="#262d33",elinewidth=.8,label=inst)
            for family,color in colors.items():
                anchor=output["models"][family]["survey"][inst]["regions"][region]
                energy=np.asarray(anchor["energy_TeV"])
                if not len(energy):
                    continue
                curves=[np.array(x["survey"][inst]["regions"][region]["hadronic_intensity_per_TeV_cm2_s_sr"])
                        for k,x in output["models"].items() if k.startswith(family+"_")]
                if curves:
                    ax.fill_between(energy,np.min(curves,axis=0)*energy**2,np.max(curves,axis=0)*energy**2,
                                    facecolor=color,alpha=.23,linewidth=0)
                ax.plot(energy,np.asarray(anchor["hadronic_intensity_per_TeV_cm2_s_sr"])*energy**2,
                        color=color,linewidth=1.2,ls="-" if inst=="WCDA" else "--",
                        label=family.title() if inst=="WCDA" else None)
        ax.set(title=region.capitalize()+" Galactic plane",xscale="log",yscale="log",xlabel="True photon energy [TeV]")
    axes[0].set_ylabel(r"$E^2\,{\rm d}\Phi/{\rm d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axes[0].legend(frameon=False,fontsize=7.3,ncols=2)
    fig.savefig(a.out/"tev_nuclear_scenarios.pdf")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ensemble","prior","wcda","km2a","tables","out"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
