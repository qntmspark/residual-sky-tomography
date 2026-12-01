"""Cycle 4 production entry points using documented native public-data caches."""
import os
from pathlib import Path

root=Path(os.environ["RST_RESEARCH_CACHE"]).resolve()
archive=Path(os.environ["RST_ARCHIVE_CACHE"]).resolve()
old=root/"cycle2"
prior=root/"cycle3"
new=root/"cycle4"
python=Path(os.environ.get("RST_RESEARCH_PYTHON",str(root/"mamba/envs/neutrinos/bin/python")))
fermi=Path(os.environ.get("RST_FERMI_ENV",str(root/"mamba/envs/fermi")))
mamba=Path(os.environ.get("RST_MICROMAMBA",str(root/"bin/micromamba")))


rule all:
    input:
        new/"results/production/production_likelihood.json",
        new/"results/matched/matched_photons.json",
        new/"results/discrepancy/foreground_worlds.json",
        new/"results/foreground_profiles/observed_nuisance_profile.json",
        new/"results/graph_holdout/holdout_geometry.json",
        new/"results/tracks/conditional_validation.json",
        new/"results/nuclei/nuclear_ensemble.json",
        new/"results/nuclei/nuclear_knee_shape.json",
        new/"results/tracks/track_photon_scenarios.json",
        new/"results/tev_ensemble/tev_nuclear_scenarios.json",
        new/"results/fine_cross_epoch/cross_epoch_tails.json",


rule acquire_additional:
    input:
        "data/manifests/cycle4-inputs.json",
    output:
        new/"results/observations/additional_input_receipt.json",
    shell:
        "PYTHONPATH=$PWD/src:${{PYTHONPATH:-}} {python:q} scripts/acquire_cycle4_inputs.py "
        "--research {root:q} --archive {archive:q} --manifest {input:q} --receipt {output:q}"


rule production:
    input:
        frontier=prior/"fold_lat262/fold.json",
        bright=prior/"bright_models/selection.json",
        old=old/"fold104/fold.json",
        additional=rules.acquire_additional.output,
        cfg="configs/cycle4/production.json",
        driver="scripts/run_cycle4_lat.sh",
    output:
        new/"results/production/production_likelihood.json",
        new/"results/matched/matched_photons.json",
    threads: 14
    shell:
        "RST_RESEARCH_PYTHON={python:q} RST_FERMI_ENV={fermi:q} RST_MICROMAMBA={mamba:q} "
        "bash {input.driver:q} {root:q} {archive:q}"


rule discrepancy:
    input:
        atlas=prior/"results/lat104/base_min_full.fits",
        alternative=prior/"results/lat104/gamma_optimized_min_full.fits",
    output:
        new/"results/discrepancy/foreground_worlds.json",
    params:
        folds=prior/"foreground_fold104",
        bright=prior/"bright_fold104",
        out=new/"results/discrepancy",
    threads: 2
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/lat_cycle4_discrepancy.py "
        "--atlas {input.atlas:q} --alt-atlas {input.alternative:q} --fold {params.folds:q} "
        "--bright {params.bright:q} --out {params.out:q} --workers {threads}"


rule track_conditioning:
    input:
        large=prior/"results/tracks/response_large/track_response.npz",
        small=prior/"results/tracks/response_small/track_response.npz",
    output:
        new/"results/tracks/conditional_validation.json",
    params:
        out=new/"results/tracks",
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/dr2_cycle4_validation.py "
        "--small {input.small:q} --large {input.large:q} --out {params.out:q}"

rule foreground_profiles:
    input:
        atlas=prior/"results/lat104/base_min_full.fits",
        alternative=prior/"results/lat104/gamma_optimized_min_full.fits",
        components=prior/"foreground_fold104",
    output:
        new/"results/foreground_profiles/observed_nuisance_profile.json",
    params:
        out=new/"results/foreground_profiles",
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/lat_cycle4_profile.py "
        "--atlas {input.atlas:q} --alt-atlas {input.alternative:q} --fold {input.components:q} --out {params.out:q}"

rule graph_holdout:
    input:
        atlas=prior/"results/lat104/base_min_full.fits",
        alternate=prior/"results/lat104_xco/trial_radial_xco_full.fits",
        graphs="results/cycle2/graphs",
        folded=prior/"foreground_fold104",
        older=old/"fold104_physics_graph",
    output:
        new/"results/graph_holdout/holdout_geometry.json",
    params:
        out=new/"results/graph_holdout",
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/graph_cycle4_generalization.py "
        "--atlas {input.atlas:q} --unknown-atlas {input.alternate:q} --graphs {input.graphs:q} "
        "--new-fold {input.folded:q} --old-fold {input.older:q} --out {params.out:q}"


rule nuclei:
    input:
        grid=prior/"propagation_refined/conventional/output/model.fits.gz",
        radial=prior/"propagation_refined/radial/output/model.fits.gz",
        additional=rules.acquire_additional.output,
    output:
        new/"results/nuclei/nuclear_ensemble.json",
    params:
        inputs=new/"cr_archive",
        anchors=prior/"propagation_refined",
        dragon=old/"software/dragon2",
        work=new/"nuclei_ensemble",
        out=new/"results/nuclei",
    threads: 2
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src:${{PYTHONPATH:-}} {python:q} scripts/dragon_cycle4_ensemble.py "
        "--archive {params.inputs:q} --anchors {params.anchors:q} --dragon {params.dragon:q} "
        "--work {params.work:q} --out {params.out:q} --workers {threads}"


rule high_energy:
    input:
        rules.nuclei.output,
        "scripts/run_cycle4_high_energy.sh",
    output:
        tracks=new/"results/tracks/track_photon_scenarios.json",
        photons=new/"results/tev_ensemble/tev_nuclear_scenarios.json",
    threads: 4
    shell:
        "RST_RESEARCH_PYTHON={python:q} bash scripts/run_cycle4_high_energy.sh {root:q} {archive:q}"


rule knee_shape:
    input:
        rules.nuclei.output,
    output:
        new/"results/nuclei/nuclear_knee_shape.json",
    params:
        anchors=prior/"propagation_refined",
        cases=new/"nuclei_ensemble",
        out=new/"results/nuclei",
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/cr_cycle4_knee.py "
        "--anchors {params.anchors:q} --ensemble {params.cases:q} --out {params.out:q}"


rule epoch_tails:
    input:
        rules.production.output[0],
        graphs="results/cycle2/graphs",
    output:
        new/"results/fine_cross_epoch/cross_epoch_tails.json",
    params:
        early=new/"results/production/early",
        late=new/"results/production/late",
        out=new/"results/fine_cross_epoch",
    threads: 4
    shell:
        "OPENBLAS_NUM_THREADS=1 PYTHONPATH=$PWD/src {python:q} scripts/graph_cycle4_epoch_tails.py "
        "--early {params.early:q} --late {params.late:q} --graphs {input.graphs:q} "
        "--out {params.out:q} --workers {threads}"
