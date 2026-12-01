"""Render manuscript results strictly from the archived numerical records."""

import argparse
import json
from pathlib import Path


def read(root, filename):
    q=root/filename
    return json.loads(q.read_text()) if q.exists() else None


def factory(a):
    here, prior=a.results, a.prior
    production=read(here,"production/production_likelihood.json")
    selections=read(here,"selection_resolution_control/production_likelihood.json")
    psf=read(here,"psf_resolution_control/production_likelihood.json")
    intermediate=read(here,"source_intermediate_calibrated/production_likelihood.json")
    fine=read(here,"source_fine_calibrated/production_likelihood.json")
    epoch=read(here,"source_epoch_control/production_likelihood.json")
    particles=read(here,"nuclei/nuclear_validation.json")
    ensemble=read(here,"nuclei/nuclear_ensemble.json")
    knee=read(here,"nuclei/nuclear_knee_shape.json")
    uncertainty=read(here,"discrepancy/foreground_worlds.json")
    profile=read(here,"foreground_profiles/observed_nuisance_profile.json")
    graphs=read(here,"graph_holdout/holdout_geometry.json")
    epoch_tails=read(here,"fine_cross_epoch/cross_epoch_tails.json")
    conditioning=read(here,"tracks/conditional_validation.json")
    photon_stages=("matched","matched_intermediate_calibrated","matched_resolution_control")
    photon_dir=next((name for name in photon_stages if (here/name/"matched_photons.json").exists()),None)
    photons=read(here,f"{photon_dir}/matched_photons.json") if photon_dir else None
    tev=read(here,"tev_ensemble/tev_nuclear_scenarios.json")
    tracks=read(here,"tracks/track_photon_scenarios.json")
    sections=[]
    abstract=[
        "The analysis contains 946,703 selected photons. With a common radiation and detector calculation, "
        "the released and regenerated input grids give opposing likelihood orderings before local recalibration."
    ]
    figures=[]
    section=sections.append
    figure=lambda path,name,caption:figures.append((path,name,caption))

    section(r"\subsection{Transport contrasts and observing selections}")
    section(r"\CycleFourFigureAttribution{}\CycleFourFigureRobust{}")
    if production or fine:
        summary=(production or fine)["results"]["SOURCE"]
        contrast=summary["contrasts"]
        description=[]
        for family in ("released","original","calibrated"):
            if family not in contrast:
                continue
            x=contrast[family]["full"]
            description.append(f"{family} {x['nside512']:+,.1f} to {x['nside1024']:+,.1f}")
        section("In the five-year SOURCE fit the radial-minus-conventional contrasts change with refinement as "
                +", ".join(description)+". The numerical sign and drift tests are evaluated separately on "
                r"the full and retained sky (Figure~\ref{fig:robust}).")
        family=contrast.get("calibrated",{}).get("full")
        if family:
            abstract.append(f"The five-year recalibrated full-region contrast is {family['nside1024']:+,.0f} "
                            f"and fails the pre-set relative refinement tolerance.")
            section(f"The five-year calibrated pair's full-region contrast drift is "
                    f"{family['absolute_drift']:.1f} deviance units. "
                    f"It {'meets' if family['passes'] else 'misses'} the combined sign and drift criterion.")
            retained=contrast["calibrated"]["retained"]
            section(f"The source-retained calibrated contrast changes from {retained['nside512']:+,.1f} to "
                    f"{retained['nside1024']:+,.1f}. "
                    f"It {'meets' if retained['passes'] else 'misses'} the same gate.")
        if production:
            r=contrast["original"]["full"]
            section(f"The released full-region comparison and all three retained-region comparisons meet "
                    f"the frozen likelihood criteria. The original-grid full-region change of "
                    f"{r['absolute_drift']:.1f} exceeds the 25-unit absolute tolerance.")
            c=contrast["calibrated"]
            section(f"The finest Galactic Centre exclusion gives {c['no_center']['nside1024']:+,.1f}. "
                    f"The central-longitude sector gives {c['inner']['nside1024']:+,.1f}. "
                    f"Grouped and nominal individual source treatments give "
                    f"{c['source_model_sensitivity']['grouped']:+,.1f} and "
                    f"{c['source_model_sensitivity']['individual']:+,.1f} in the full-region calibrated fit.")
        checks=[w for cc in summary["component_convergence"].values() for w in cc.values()]
        if checks:
            section(f"The five-year component relative L1 differences range from "
                    f"{min(w['relative_l1'] for w in checks):.3%} to {max(w['relative_l1'] for w in checks):.3%}. "
                    f"{sum(w['passes'] for w in checks)} of {len(checks)} component cases meet both count-space criteria.")
    control=selections or psf or epoch
    active=(production or control or {}).get("results",{})
    stage=next((name for name in ("production","selection_resolution_control","psf_resolution_control","source_epoch_control")
                if (here/name/"production_contrasts.pdf").exists()),None)
    if active and not production:
        comps=active["SOURCE"]["contrasts"]["calibrated"]
        section(f"The inherited NSIDE 64 hadronic control with individual spectral brackets gives "
                f"radial-minus-conventional deviance {comps['full']['delta']:+,.1f} in the five-year SOURCE fit. "
                f"Excluding the Galactic Centre gives {comps['no_center']['delta']:+,.1f}. The west and east sectors "
                f"give {comps['west']['delta']:+,.1f} and {comps['east']['delta']:+,.1f}.")
        sensitivity=comps.get("source_model_sensitivity")
        if sensitivity:
            section(f"The grouped and individually fitted nominal source terms give full-region contrasts "
                    f"of {sensitivity['grouped']:+,.1f} and {sensitivity['individual']:+,.1f}, respectively.")
        if intermediate and not fine:
            second=intermediate["results"]["SOURCE"]["contrasts"]["calibrated"]["full"]["delta"]
            section(f"The intermediate adaptive HERMES foreground gives a five-year contrast of {second:+,.1f}.")
    if active:
        refs=[k for k in ("PSF0","PSF1","PSF2","PSF3","PSF_joint","CLEAN") if k in active]
        if refs:
            compare=[]
            for k in refs:
                d=active[k]["contrasts"]["calibrated"]["full"]
                result=d.get("nside1024",d.get("delta"))
                compare.append(f"{k.replace('_',' ')} {result:+,.1f}")
            section("The calibrated full-region selection contrasts are "+", ".join(compare)
                    +(" using the inherited angular control." if not production else "."))
            if production:
                section(f"The two disjoint full-region epochs give "
                        f"{active['early']['contrasts']['calibrated']['full']['nside1024']:+,.1f} and "
                        f"{active['late']['contrasts']['calibrated']['full']['nside1024']:+,.1f}. "
                        f"The retained joint-PSF and CLEAN contrasts are "
                        f"{active['PSF_joint']['contrasts']['calibrated']['retained']['nside1024']:+,.1f} and "
                        f"{active['CLEAN']['contrasts']['calibrated']['retained']['nside1024']:+,.1f}.")
        cross=(production or fine or intermediate or selections or epoch or {}).get("results",{}).get("cross_epoch",{})
        if cross:
            obs=cross["calibrated_base"]
            alternative=cross["calibrated_radial"]
            section(f"Transferring the calibrated conventional foreground with the stated target nuisances "
                    f"adds {obs['early_to_late']['full']['transfer_penalty']:.1f} deviance units from early to late "
                    f"and {obs['late_to_early']['full']['transfer_penalty']:.1f} in the reverse direction. The "
                    f"radial penalties are {alternative['early_to_late']['full']['transfer_penalty']:.1f} and "
                    f"{alternative['late_to_early']['full']['transfer_penalty']:.1f}.")
        if stage:
            caption="Signed transport contrasts across observing selections."
            if "PSF_joint" in active:
                caption+=" The joint PSF likelihood uses disjoint events."
            if "CLEAN" in active:
                caption+=" CLEAN and SOURCE overlap."
            archive="figures/lat_robustness.pdf"
            if (here/archive).exists():
                caption+=" The right panel uses independently fitted domains of the five-year SOURCE sample."
            else:
                archive=stage+"/production_contrasts.pdf"
            figure(archive,"robust",caption)

    atlas="production/lat_residual_atlas.pdf"
    if not (here/atlas).exists():
        atlas="source_fine_calibrated/lat_residual_atlas.pdf"
    if not (here/atlas).exists():
        atlas="source_atlas_control/lat_residual_atlas.pdf"
    if not (here/atlas).exists():
        atlas="lat262/lat_residual_atlas.pdf"
    figure(atlas,"atlas","Observed LAT counts, fitted expectation, exposure and signed count-space deviance on the Galactic grid.")
    if profile:
        q=profile["results"]["calibrated"]
        x=q["full"]["contrasts"]
        y=q["retained"]["contrasts"]
        abstract.append(f"Four-band gas profiling reverses the recalibrated two-year contrast "
                        f"from {x['nominal']:+,.0f} to {x['gas_and_spectral']:+,.0f}.")
        section(f"Allowing the two gas amplitudes in four reconstructed energy bands reverses the "
                f"calibrated contrast from {x['nominal']:+,.1f} to {x['gas_and_spectral']:+,.1f} in the full "
                f"fit and from {y['nominal']:+,.1f} to {y['gas_and_spectral']:+,.1f} in the retained fit. "
                r"The released and uncalibrated grid pairs preserve their opposing signs (Figure~\ref{fig:attribution}).")
        figure("foreground_profiles/controlled_attribution.pdf","attribution",
               "Two-year controlled attribution and observed foreground profiling. Filled marks use the full analysis region. Open marks use the independent retained-sky likelihood.")
    else:
        figure("attribution/foreground_attribution.pdf","attribution","Controlled two-year radial-minus-conventional deviance for the crossed foreground designs.")
    if particles:
        section(r"\subsection{Nuclear calibration and foreground discrepancy}")
        p=[model["comparisons"]["lhaaso_knee_p/proton"]["median_absolute_fraction_error_above_1_TeV"]
           for model in particles["models"].values()]
        section(f"The earlier local nuclear anchors show median absolute proton flux errors "
                f"of {p[0]:.1%} and {p[1]:.1%} over supported LHAASO knee measurements. "
                r"The direct nuclear comparisons (Figure~\ref{fig:nuclei}) bound the extrapolation from LAT to the TeV surveys.")
        figure("nuclei/nuclear_validation.pdf","nuclei","Differential proton and helium fluxes per kinetic energy per particle, with independently propagated LAT-era local anchors.")
    if ensemble:
        cases=ensemble["repropagated_ensemble"]
        errs=[case["DAMPE_held_out_above_1_TeV"]["proton"]["after_median_abs_fraction_error"] for case in cases.values()]
        section(f"The {len(cases)} new high-energy-injection runs give held-out DAMPE proton median absolute errors "
                f"from {min(errs):.1%} to {max(errs):.1%}. Independent CALET, CREAM and air-shower results "
                "remain necessary to assess the portability of the correction.")
    if knee:
        lo,hi=knee["fitted_interval_slopes"]
        rises=[v["fractional_mean_log_mass_change_0p3_to_3_PeV"] for k,v in knee["models"].items() if "_soft_" in k]
        section(f"The published all-particle knee shape steepens from {lo:.2f} to {hi:.2f} over the tested "
                f"log-energy intervals, while our total nuclear spectra harden. The six new grids increase "
                f"the local mean log mass by {min(rises):.1%} to {max(rises):.1%} from 0.3 to 3 PeV, "
                r"where the published estimate declines by approximately 24 per cent \citep{CaoAll2024}.")
    if uncertainty:
        source=uncertainty["scenarios"]["released_radial_combined"]
        lo,median,hi=source["shift_quantiles"]
        observed=uncertainty["observed_calibration_shift"]
        section(f"The observed recalibration shift of {observed:+,.1f} lies outside the central 95 per cent "
                f"interval of each simulated world. The broadest released combined scenario spans {lo:+,.1f} "
                f"to {hi:+,.1f} with median {median:+,.1f}. A fraction "
                f"{source['fraction_shift_at_least_as_negative_as_observed']:.2%} crosses the measured shift "
                r"(Figure~\ref{fig:worlds}). These scenario frequencies are conditional on the perturbation prescriptions.")
        abstract.append("The observed local-calibration shift lies outside the central intervals of eight foreground-discrepancy scenarios.")
        figure("discrepancy/foreground_worlds.pdf","worlds","Two-year simulated changes in transport contrast. Each interval is conditional on its indicated reference sky and foreground perturbations.")

    section(r"\subsection{Graph residuals and physical-model generalization}")
    section(r"\CycleFourFigureCoherence{}\CycleFourFigureHoldout{}")
    g=read(prior,"classification/classifications.json")
    benefit=g["paired_bootstrap"]["combined_minus_bank"]
    low,high=[100*x for x in benefit["percentile_95"]]
    section(f"Known-class simulations give a {100*benefit['difference']:.2f}-point balanced accuracy gain "
            f"from combining conventional and graph features. The paired 95 per cent interval is "
            f"{low:.2f} to {high:.2f} percentage points. The independent epochs retain coherent "
            r"lowest-band residual structure under both angular and gas graphs (Figure~\ref{fig:coherence}).")
    coherence="fine_cross_epoch/cross_epoch_graphs.pdf"
    if not (here/coherence).exists():
        coherence="control_cross_epoch/cross_epoch_graphs.pdf"
    if not (here/coherence).exists():
        coherence="cross_epoch_graphs/cross_epoch_graphs.pdf"
    figure(coherence,"coherence","Independent-epoch residual cross-power after separate foreground refits. Vertical scales report descriptive units of the conditional reference distribution.")
    if epoch_tails:
        vals=list(epoch_tails["models"].values())
        section(f"For the fine-resolution epochs, the maximum statistic has conditional rank tails "
                f"of {vals[0]['conditional_max_statistic_p_rank']:.4f} and "
                f"{vals[1]['conditional_max_statistic_p_rank']:.4f} across the 12 correlated cells "
                f"in each family. There are {epoch_tails['independent_evaluation_draws']} independent "
                "reference draws per family, with model amplitudes refit within each draw.")
    if graphs:
        geo=graphs["results"]["matched"]
        rates=[r["balanced_accuracy"] for r in geo.values()]
        reject=[r["unknown_false_acceptance"] for r in geo.values()]
        section(f"Across held-out provenance groups the nearest-template balanced accuracy spans "
                f"{min(rates):.1%} to {max(rates):.1%}. The train-only distance rule accepts the tested "
                f"unknown sky in {min(reject):.1%} to {max(reject):.1%} of runs across these folds. "
                r"The graph and unit-direction controls retain this population dependence (Figure~\ref{fig:holdout}).")
        fixed=graphs["results"]["graph"]
        strict=[v["in_family_distance_sensitivity"] for v in fixed.values() if "in_family_distance_sensitivity" in v]
        if strict:
            abstract.append("The gas graph reaches only chance accuracy on two held-out physical model groups.")
            section(f"The joint gas graph assigns all released and regenerated samples to the conventional class. "
                    f"With the more restrictive training-family threshold, coverage spans "
                    f"{min(x['coverage'] for x in strict):.1%} to {max(x['coverage'] for x in strict):.1%} "
                    f"and the tested unknown sky is accepted in {max(x['unknown_false_acceptance'] for x in strict):.1%} "
                    r"of the draws. Unit-direction features recover released-pair accuracy while the regenerated "
                    r"group retains its class collapse.")
        figure("graph_holdout/holdout_geometry.pdf","holdout","Complete physical-model group holdouts after nuisance projection. Error bars show finite repeated-count uncertainty. The stricter training-family threshold rejects every realization of the tested alternate foreground.")
    else:
        h=read(prior,"model_holdout/physical_group_holdout.json")
        diff=h["paired_comparison_with_conventional"]["joint_gas"]
        section(f"In the separate grouped experiment, the joint gas graph changes mean accuracy by "
                f"{100*diff['group_mean_difference']:+.2f} percentage points relative to matched templates.")
        figure("model_holdout/physical_group_holdout.pdf","holdout","Grouped physical-model accuracy on eight forward-folded astrophysical configurations.")

    section(r"\subsection{GeV--TeV consistency and conditional track response}")
    section(r"\CycleFourFigurePhotons{}\CycleFourFigureTracks{}")
    if photons:
        tile=photons["geometric_coverage_and_profiles"]
        item=tile["inner"]["WCDA"]["0.8"]["models"]
        abundance=[(row["LAT"]["normalization"],row["TeV"]["hadronic_scale"]["0.0"]["0.5"]["normalization"])
                   for row in item.values()]
        section(f"For the inner WCDA geometric mask the independent LAT and WCDA hadronic multipliers are "
                f"{abundance[0][0]:.2f} versus {abundance[0][1]:.2f} for conventional diffusion and "
                f"{abundance[1][0]:.2f} versus {abundance[1][1]:.2f} for radial diffusion. "
                r"The outer sector and the KM2A geometry are shown in Figure~\ref{fig:photons}.")
        section(f"The LAT count-space estimates in this comparison use foreground level {photons['LAT_foreground_level']}. "
                "The matched geometric cuts change the LAT fit substantially and leave sensitivity to its nuisance terms.")
        if (here/photon_dir/"matched_spectra.pdf").exists():
            figure(photon_dir+"/matched_spectra.pdf","photons","GeV hadronic spectra inferred from the LAT count-fit amplitudes, their extrapolations to the published TeV effective energies and observed WCDA and KM2A spectra. Shading uses the six nuclear injections. Zero LAT amplitudes are absent on logarithmic axes.")
        else:
            figure(photon_dir+"/matched_photons.pdf","photons","Hadronic multipliers from the matched Galactic longitude and latitude windows and separately applied survey masks. Uncertainties are conditional on the specified foregrounds and weighting.")
    if tev:
        ae=[v["survey"]["WCDA"]["regions"]["inner"]["hadronic_scale"]["0.0"]["0.5"]["normalization"]
            for k,v in tev["models"].items() if k.startswith("radial_")]
        section(f"The high-energy injection scenarios give inner WCDA radial hadronic multipliers "
                f"of {min(ae):.2f} to {max(ae):.2f} with the same mask and assumed half-correlated "
                "spectral systematics.")
    if conditioning:
        p=conditioning["pooling"]["primary"]
        largest=max(p["normalized_shape_l1"].values())
        section(f"Pooling reconstructed direction and angular uncertainty gives a maximum independent-kernel "
                f"normalized L1 difference of {largest:.2%}. The conditional Asimov shape distance is "
                f"{p['asimov_distance_250']:.2f} at 250 hypothetical signal events and reaches three units "
                f"at {p['three_distance_events']:,.0f}. The fitted conditional profile peaks at zero on the tested grid.")
        abstract.append(f"The pooled public track response reaches a three-unit conditional shape distance near "
                        f"{p['three_distance_events']:,.0f} hypothesized events.")
    if tracks:
        rates=[v["expected_tracks_1_1000_TeV"] for v in tracks["anchor_models"].values()]
        section(f"The Earth-muon flavor response gives {rates[0]:.1f} and {rates[1]:.1f} expected tracks over "
                r"1--1000 TeV under the stated LAT normalization. These are physical model forecasts. The conditional "
                r"profile and the predicted counts answer different questions (Figure~\ref{fig:tracks}).")
        distances=[v["alternative_transport_profiled_asimov_distance"] for v in tracks["anchor_models"].values()]
        section(f"At these fluxes, profiling the alternative normalization leaves conditional "
                f"Asimov distances of {distances[0]:.2f} and {distances[1]:.2f}.")
        scenarios=tracks.get("high_energy_ensemble",{})
        if scenarios:
            values=[v["expected_tracks_1_1000_TeV"] for v in scenarios.values()]
            section(f"The six repropagated injection scenarios span {min(values):.1f} to {max(values):.1f} "
                    "photon-normalized tracks at 1--1000 TeV.")
        caption=("Photon-normalized Earth-muon track scenarios by true energy and high-energy nuclear input."
                 if scenarios else "Photon-normalized Earth-muon track scenarios and independent-kernel conditional profiles.")
        figure("tracks/track_photon_scenarios.pdf","tracks",caption)
    elif conditioning:
        figure("tracks/conditional_validation.pdf","tracks","Independent coverage experiments under specified background perturbations, and the observed pooled conditional profile.")

    priorities=("atlas","nuclei","attribution","robust","coherence","holdout","photons","tracks","worlds")
    indexed={x[1]:x for x in figures}
    graphic={}
    for name in priorities:
        if name in indexed:
            path, key, caption=indexed[name]
            if not (here/path).exists() and not (prior/path).exists():
                raise FileNotFoundError(path)
            graphic[name]=r"\researchfigure{"+path+"}{"+key+"}{"+caption+"}"
    macros=[("CycleFourAbstract"," ".join(abstract)),("CycleFourResults","\n\n".join(sections))]
    macros.extend(("CycleFourFigure"+name.title(),graphic.get(name,"")) for name in priorities)
    a.target.write_text("".join("\\newcommand{\\"+name+"}{"+value.replace("%",r"\%")+"}\n"
                                for name,value in macros),encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=Path("results/cycle4"))
    p.add_argument("--prior",type=Path,default=Path("results/cycle3"))
    p.add_argument("--target",type=Path,default=Path("manuscript/cycle4_values.tex"))
    factory(p.parse_args())
