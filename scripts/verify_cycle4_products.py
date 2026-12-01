"""Reproduce central count fits and track distances from archived detector products."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from dr2_cycle4_scenarios import collect, distance
from dr2_cycle4_validation import prepare
from lat_cycle4_profile import variants
from lat_cycle4_production import contrast_gate, fit_one, supported_fit
from residual_sky.cycle3_tracks import conditional_kl


def byte_information(path):
    raw=path.read_bytes()
    if path.suffix in {".txt",".json",".md",".csv",".log",".tex"}:
        raw=raw.replace(b"\r\n",b"\n")
    return len(raw),hashlib.sha256(raw).hexdigest()


def verify_prior(root):
    ledgers={name:json.loads((root/f"data/manifests/{name}-derived-products.json").read_text())["products"]
             for name in ("cycle2","cycle3")}
    for name,items in ledgers.items():
        for product in items:
            size,digest=byte_information(root/product["file"])
            if (size,digest)!=(product["bytes"],product["sha256"]):
                raise ValueError(f"Prior {name} artifact differs: {product['file']}")
    return {key:len(value) for key,value in ledgers.items()}


def central_fits(folder):
    atlas=np.load(folder/"source_response_bank.npz")
    records=json.loads((folder/"production_likelihood.json").read_text())["results"]["SOURCE"]
    count=atlas["counts"]
    nuisance=atlas["nuisance"]
    fit_count=0
    worst=0.
    for label,case in records["fits"].items():
        for level,regions in case.items():
            x=np.concatenate((atlas[f"{label}_{level}"],nuisance),axis=-1).astype(float)
            for domain,pixels in (("full",np.ones_like(atlas["retained"])),("retained",atlas["retained"])):
                result,_=fit_one(count,x,pixels)
                error=abs(result.deviance-regions[domain]["deviance"])
                np.testing.assert_allclose(result.deviance,regions[domain]["deviance"],atol=.02,rtol=0.)
                worst=max(error,worst)
                fit_count+=1
    return {"source_fits":fit_count,"maximum_deviance_difference":worst}


def central_profiles(folder):
    bank=np.load(folder/"nuisance_response_bank.npz")
    reported=json.loads((folder/"observed_nuisance_profile.json").read_text())["results"]
    observed=bank["counts"]
    retained=bank["retained"]
    cases=0
    worst=0.
    for family,item in reported.items():
        for label in ("base","radial"):
            case=f"{family}_{label}"
            nominal=np.column_stack((bank[case],bank["shared"])).astype(float)
            alternative=bank.get(case+"_constant_co")
            for key,design in variants(nominal,alternative,bank["radial_ic"]):
                for domain,mask in (("full",np.ones_like(retained)),("retained",retained)):
                    fit=supported_fit(observed[mask],design[mask])
                    expected=item[domain][label][key]["deviance"]
                    np.testing.assert_allclose(fit.deviance,expected,atol=.02,rtol=0.)
                    worst=max(worst,abs(fit.deviance-expected))
                    cases+=1
    return {"profile_fits":cases,"maximum_deviance_difference":worst}


def production_gates(folder):
    production=json.loads((folder/"production_likelihood.json").read_text())
    config=production["configuration"]
    components=[]
    contrasts=[]
    for entry in production["results"].values():
        for gas in entry.get("component_convergence",{}).values():
            for report in gas.values():
                good=(report["relative_l1"]<=config["component_relative_l1_max"] and
                      max(abs(x) for x in report["relative_band_totals"])<=config["component_band_total_fraction_max"])
                if good!=report["passes"]:
                    raise ValueError("Production component gate does not reproduce")
                components.append(good)
        for family in entry.get("contrasts",{}).values():
            for report in family.values():
                if "nside512" in report:
                    new=contrast_gate(report["nside512"],report["nside1024"],config)
                    if new!=report:
                        raise ValueError("Production contrast gate does not reproduce")
                    contrasts.append(new["passes"])
    return {"checked_components":len(components),"passing_components":sum(components),
            "checked_transport_contrasts":len(contrasts),"passing_transport_contrasts":sum(contrasts)}


def physical_tracks(folder):
    reference=json.loads((folder/"track_photon_scenarios.json").read_text())
    scaling=reference["photon_scaling"]
    rates={}
    for file,key in (("response_82034","anchor_models"),("ensemble_response","high_energy_ensemble")):
        total,models,record,_=collect(folder/file/"flavored_response.npz",scaling)
        rates[key]={}
        for label,v in record.items():
            actual=v["expected_tracks_1_1000_TeV"]
            expected=reference[key][label]
            np.testing.assert_allclose(actual,expected["expected_tracks_1_1000_TeV"],rtol=1e-9)
            case,_,variant=label.partition("_")
            alternate="radial" if case=="conventional" else "conventional"
            if variant:
                alternate+="_"+variant
            np.testing.assert_allclose(distance(total,models[label],models[alternate]),
                                       expected["alternative_transport_profiled_asimov_distance"],atol=1e-8)
            rates[key][label]=actual
    return rates


def graph_rank_tails(folder):
    summary=json.loads((folder/"cross_epoch_tails.json").read_text())
    rates={}
    with np.load(folder/"cross_epoch_simulation_draws.npz") as draws:
        for name,record in summary["models"].items():
            calibration=draws[name+"_calibration"]
            evaluation=draws[name+"_evaluation"]
            observed=np.asarray(record["observed_cross_power"])
            centre=calibration.mean(axis=0)
            scale=calibration.std(axis=0,ddof=1)
            simulated=((evaluation-centre)/scale).max(axis=(1,2))
            threshold=((observed-centre)/scale).max()
            p=(1+np.count_nonzero(simulated>=threshold))/(len(simulated)+1)
            np.testing.assert_allclose(p,record["conditional_max_statistic_p_rank"],rtol=1e-12)
            rates[name]=float(p)
    return rates


MANIFEST=Path("data/manifests/cycle4-derived-products.json")


def products(root):
    expected=(
        *(root/"results/cycle4").rglob("*"),
        *(root/"manuscript").glob("cycle4*"),
        *(root/"reports").glob("cycle4*"),
        root/"reports/hermes-reproduction-cycle4.md",
        root/"configs/cycle4/production.json",
        root/"data/manifests/cycle4-inputs.json",
    )
    records=[]
    for path in sorted(x for x in expected if x.is_file()):
        size,checksum=byte_information(path)
        records.append({"file":path.relative_to(root).as_posix(),"bytes":size,"sha256":checksum})
    return records


def run(a):
    rooted=a.root.resolve()
    if a.write_ledger:
        (rooted/MANIFEST).write_text(json.dumps({"products":products(rooted)},indent=2)+"\n",encoding="utf-8")
        return
    verified=None
    if (rooted/MANIFEST).exists():
        expected=json.loads((rooted/MANIFEST).read_text())["products"]
        if expected!=products(rooted):
            raise ValueError("Cycle 4 products differ from the checksum manifest")
        verified=len(expected)
    cycle=rooted/"results/cycle4"
    selected={}
    for path in ("production","source_fine_calibrated","selection_resolution_control",
                 "source_intermediate_calibrated","source64_reproduce"):
        stage=cycle/path
        if (stage/"source_response_bank.npz").exists():
            selected[path]=central_fits(stage)
    if not selected:
        raise FileNotFoundError("No committed SOURCE response bank to refit")
    prior=verify_prior(rooted)
    integrated=cycle/"tracks/conditional_validation.json"
    product=np.load(rooted/"results/cycle3/tracks/response_large/track_response.npz")
    results=json.loads(integrated.read_text())["pooling"]["primary"]
    n,b,c=prepare(product,results["grouping"])
    x,y=c.values()
    distance=float(np.sqrt(2*conditional_kl(b,x,y,250.)))
    np.testing.assert_allclose(distance,results["asimov_distance_250"],rtol=2e-10)
    out={"earlier_result_products_verified":prior,"independent_source_refits":selected,
         "independent_observed_foreground_profile_refits":central_profiles(cycle/"foreground_profiles"),
         "reproduced_pooled_250_event_conditional_distance":distance,
         "verified_cycle4_artifacts":verified,
         "scope":"Reproduce conditional track integration summaries and likelihood fits on archived detector predictions. "
                 "Acquisition, propagation, sky generation and Fermitools folding are upstream stages."}
    if (cycle/"production/production_likelihood.json").exists():
        out["reproduced_production_gate_counts"]=production_gates(cycle/"production")
        out["reproduced_flavor_resolved_physical_rates"]=physical_tracks(cycle/"tracks")
    if (cycle/"fine_cross_epoch/cross_epoch_tails.json").exists():
        out["reproduced_cross_epoch_conditional_rank_tails"]=graph_rank_tails(cycle/"fine_cross_epoch")
    if a.report:
        a.report.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path("."))
    p.add_argument("--report",type=Path)
    p.add_argument("--write-ledger",action="store_true")
    run(p.parse_args())
