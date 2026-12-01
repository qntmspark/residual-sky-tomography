"""Reproduce the primary Cycle 3 archives on native Linux storage."""
import os
from pathlib import Path
import subprocess

CACHE=Path(os.environ["RST_RESEARCH_CACHE"]).resolve()
OLD=CACHE/"cycle2"
NEW=CACHE/"cycle3"
PY=Path(os.environ.get("RST_RESEARCH_PYTHON",str(CACHE/"mamba/envs/neutrinos/bin/python")))
FERMI=Path(os.environ.get("RST_FERMI_ENV",str(CACHE/"mamba/envs/fermi")))
MAMBA=Path(os.environ.get("RST_MICROMAMBA",str(CACHE/"bin/micromamba")))

def call(script,*args,fermi=False):
    runtime=[str(MAMBA),"run","-p",str(FERMI),"python"] if fermi else [str(PY)]
    env={**os.environ,"PYTHONPATH":str(Path("src").resolve()),"OPENBLAS_NUM_THREADS":"1"}
    subprocess.run([*runtime,f"scripts/{script}.py",*map(str,args)],check=True,env=env)

rule all:
    input:
        NEW/"results/lat262/lat_fits.json",
        NEW/"results/regions/epoch_and_region_checks.json",
        NEW/"results/attribution/foreground_attribution.json",
        NEW/"results/graphs/base_min/refit_calibration.json",
        NEW/"results/graphs/gamma_optimized_min/refit_calibration.json",
        NEW/"hermes/manufactured_grid.json",

rule acquire_weekly_extension:
    output:
        OLD/"raw/lat_weeks_114_269.json",
        OLD/"raw/lat_weeks_270_271.json",
    threads: 8
    run:
        call("acquire_cycle3_lat","--raw",OLD/"raw","--first",114,"--last",269,"--workers",threads)
        call("acquire_cycle3_lat","--raw",OLD/"raw","--first",270,"--last",271,"--workers",threads)

rule early_fit:
    input:
        OLD/"lat104/observation.json",
        OLD/"fold104/fold.json",
    output:
        NEW/"results/lat104/lat_fits.json",
        NEW/"results/lat104/base_min_full.fits",
        NEW/"results/lat104/gamma_optimized_min_full.fits",
    run:
        call("lat_cycle3_atlas","--observation",OLD/"lat104","--folded",OLD/"fold104",
             "--out",NEW/"results/lat104","--families","base_min","gamma_optimized_min")

rule production:
    input:
        rules.acquire_weekly_extension.output,
        rules.early_fit.output,
    output:
        NEW/"results/lat262/lat_fits.json",
        NEW/"results/lat158_late/lat_fits.json",
    threads: 14
    shell:
        "bash scripts/run_cycle3_lat.sh {CACHE:q} {FERMI:q} {PY:q} {MAMBA:q}"

rule observing_regions:
    input:
        rules.production.output,
    output:
        NEW/"results/regions/epoch_and_region_checks.json",
    run:
        call("lat_cycle3_regions","--early",NEW/"results/lat104","--late",NEW/"results/lat158_late",
             "--combined",NEW/"results/lat262","--out",Path(output[0]).parent)

rule exact_refits:
    input:
        atlas=NEW/"results/lat104/{family}_full.fits",
        geometry=OLD/"graphs/graph_geometry.json",
    output:
        NEW/"results/graphs/{family}/refit_calibration.json",
    wildcard_constraints:
        family="base_min|gamma_optimized_min",
    run:
        call("graph_cycle3_refit","--atlas",input.atlas,"--graphs",OLD/"graphs","--out",Path(output[0]).parent)

rule corrected_hermes:
    output:
        NEW/"hermes/manufactured_grid.json",
    threads: 4
    shell:
        "bash scripts/build_hermes_cycle3.sh {OLD:q} {NEW:q} {PY:q}"

rule radiation:
    output:
        NEW/"emission/molecular_nside256_full/emission_summary.json",
        NEW/"emission/molecular_radial128/emission_summary.json",
    threads: 8
    shell:
        "bash scripts/run_cycle3_foregrounds.sh {OLD:q} {NEW:q} {PY:q}"

rule response_factorial:
    input:
        rules.radiation.output,
        rules.early_fit.output,
    output:
        NEW/"results/attribution/foreground_attribution.json",
    threads: 4
    run:
        models=NEW/"foreground_models"
        folded=NEW/"foreground_fold104"
        call("lat_cycle3_foregrounds","project","--emission",NEW/"emission","--out",models)
        import json
        groups=sorted(json.loads((models/"projection.json").read_text()))
        call("fermi_cycle2_fold","--observation",OLD/"lat104","--models",models,"--out",folded,
             "--workers",threads,"--only",*groups,fermi=True)
        call("lat_cycle3_foregrounds","fit","--observation",OLD/"lat104","--released",OLD/"fold104",
             "--original",OLD/"fold104_original","--fold",folded,"--mask",NEW/"results/lat104/base_min_full.fits",
             "--out",Path(output[0]).parent)
