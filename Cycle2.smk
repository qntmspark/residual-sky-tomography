"""Configured Cycle 2 workflow. Use native Linux for the LAT cache."""
import os
from pathlib import Path
import shlex
import subprocess
import sys

CACHE1 = Path(os.environ["RST_ARCHIVE_CACHE"]).resolve()
CACHE2 = Path(os.environ["RST_CYCLE2_CACHE"]).resolve()
RESULT = Path("results/cycle2")
FERMI = shlex.split(os.environ["RST_FERMI_PYTHON"])
NU = shlex.split(os.environ.get("RST_RESEARCH_PYTHON", sys.executable))
ISO = Path(os.environ["RST_FERMI_ISO"]).resolve()
HIST_ARCHIVE = Path(os.environ.get("RST_FSSC_ARCHIVE", str(CACHE1 / "benchmark"))).resolve()
HIST_MAPS = Path(os.environ.get("RST_FSSC_FIT_CACHE", str(CACHE1 / "fermi-fit"))).resolve()
WEEKS = {"lat04": (10, 13), "lat52": (10, 61), "lat104": (10, 113)}
COMPONENTS = ["base_min_residual.fits", "gamma_optimized_min_residual.fits"]
TARGET = config.get("period", "lat52")
SIM_PERIOD = "lat52"

def run_python(runtime, script, *args):
    env = {**os.environ, "PYTHONPATH": str(Path("src").resolve()), "OPENBLAS_NUM_THREADS": "1"}
    subprocess.run([*runtime, f"scripts/{script}.py", *map(str, args)], check=True, env=env)

rule all:
    input:
        RESULT / TARGET / "lat_fit.json",
        RESULT / TARGET / "observed_graphs.json",
        RESULT / "graphs/graph_geometry.json",
        RESULT / "simulations/graph_cycle2.json",
        RESULT / "neutrinos/dr2_reconstructed_response.json",
        RESULT / "validation/lat_v3_isotropic.json",

rule get_first_year:
    output:
        CACHE2 / "raw/lat_weeks_010_061.json",
    run:
        run_python(NU, "acquire_lat_weeks", "--first", 10, "--last", 61, "--cache", CACHE2 / "raw")

rule get_second_year:
    output:
        CACHE2 / "raw/lat_weeks_062_113.json",
    run:
        run_python(NU, "acquire_lat_weeks", "--first", 62, "--last", 113, "--cache", CACHE2 / "raw")

def input_ledger(w):
    files = [rules.get_first_year.output[0]]
    if w.period == "lat104":
        files += [rules.get_second_year.output[0]]
    return files

rule prepare_LAT:
    input:
        input_ledger,
    output:
        CACHE2 / "{period}/observation.json",
    wildcard_constraints:
        period="lat04|lat52|lat104",
    threads: 6
    run:
        begin, end = WEEKS[wildcards.period]
        run_python(FERMI, "fermi_cycle2_data", "--raw", CACHE2 / "raw", "--checkpoint",
                   CACHE2 / "weekly", "--out", Path(output[0]).parent, "--first", begin, "--last",
                   end, "--workers", threads)

rule HERMES_and_catalog:
    input:
        CACHE1 / "hermes/BaseModel_All.zip",
        CACHE1 / "fermi/gll_psc_v32.xml",
        CACHE1 / "fermi/LAT_extended_sources_14years.tgz",
    output:
        CACHE2 / "physical/gamma_optimized_min_projection.json",
    run:
        run_python(NU, "fermi_cycle2_models", "--cache", CACHE1, "--out", CACHE2 / "physical",
                   "--isotropic", ISO)

rule response_fold:
    input:
        rules.prepare_LAT.output,
        rules.HERMES_and_catalog.output,
    output:
        CACHE2 / "response_{period}/fold.json",
    threads: 12
    run:
        # Components run sequentially in this rule while point and extended
        # catalog sources run as independent batches within one component.
        run_python(FERMI, "fermi_cycle2_fold", "--observation", Path(input[0]).parent,
                   "--models", CACHE2 / "physical", "--out", Path(output[0]).parent,
                   "--workers", 1, "--catalog-batches", max(1, threads//2),
                   "--extended-batches", max(1, threads//2))

rule residual_fit:
    input:
        rules.prepare_LAT.output,
        rules.response_fold.output,
    output:
        RESULT / "{period}/lat_fit.json",
        *(RESULT / "{period}" / name for name in COMPONENTS),
    run:
        run_python(NU, "fermi_cycle2_fit", "--observation", Path(input[0]).parent,
                   "--folded", Path(input[1]).parent, "--out", Path(output[0]).parent)

rule geometry:
    input:
        rules.HERMES_and_catalog.output,
    output:
        RESULT / "graphs/graph_geometry.json",
    run:
        run_python(NU, "tracer_graph_cycle2", "--cache", CACHE1, "--catalog",
                   CACHE2 / "physical/catalog_roi.json", "--out", Path(output[0]).parent)

rule observed_graphs:
    input:
        atlas=rules.residual_fit.output,
        graph=rules.geometry.output,
    output:
        RESULT / "{period}/observed_graphs.json",
    run:
        run_python(NU, "graph_lat_observed", "--atlas", *input.atlas[1:], "--graphs",
                   Path(input.graph[0]).parent, "--out", Path(output[0]).parent)

rule simulations:
    input:
        atlas=RESULT / SIM_PERIOD / "base_min_residual.fits",
        graph=rules.geometry.output,
        config_panel="configs/graph_cycle2.json",
    output:
        RESULT / "simulations/graph_cycle2.json",
    run:
        run_python(NU, "graph_cycle2", "--config", input.config_panel, "--atlas", input.atlas,
                   "--graphs", Path(input.graph[0]).parent, "--out", Path(output[0]).parent)

rule native_transport:
    input:
        archive=CACHE1 / "hermes/BaseModel_All.zip",
        executable=CACHE2 / "software/dragon2/DRAGON",
    output:
        CACHE2 / "dragon_runs/runs_ensemble.json",
    threads: 8
    run:
        run_python(NU, "dragon2_models", "--dragon", Path(input.executable).parent,
                   "--archive", input.archive, "--work", Path(output[0]).parent, "--cases",
                   "ensemble", "--workers", max(1, threads // 2))

rule native_emission:
    input:
        rules.native_transport.output,
    output:
        *(CACHE2 / "emission" / case / "emission_summary.json" for case in (
            "trial_base", "trial_radial", "base_public_input_high", "radial_published_parameters_high")),
    threads: 12
    run:
        if len(NU) != 1:
            raise ValueError("RST_RESEARCH_PYTHON must be the direct Python path for native emission")
        subprocess.run(["bash", "scripts/run_cycle2_emission.sh", str(CACHE2), NU[0], "core"], check=True)

rule original_skies:
    input:
        rules.native_emission.output,
        rules.HERMES_and_catalog.output,
    output:
        CACHE2 / "original_models/original_lat_model_projection.json",
    run:
        run_python(NU, "prepare_original_lat_models", "--emission", CACHE2 / "emission",
                   "--models", CACHE2 / "physical", "--out", Path(output[0]).parent,
                   "--cases", "trial_base", "trial_radial")

rule original_response:
    input:
        observation=CACHE2 / "lat104/observation.json",
        archived_fold=CACHE2 / "response_lat104/fold.json",
        skies=rules.original_skies.output,
    output:
        CACHE2 / "response_lat104_original/fold.json",
    threads: 8
    run:
        folded = Path(output[0]).parent
        folded.mkdir(parents=True, exist_ok=True)
        for name in ("isotropic", "bipolar_basis", "catalog_point", "catalog_extended"):
            link = folded / name
            if not link.exists():
                link.symlink_to(Path(input.archived_fold).parent / name)
        run_python(FERMI, "fermi_cycle2_fold", "--observation", Path(input.observation).parent,
                   "--models", Path(input.skies).parent, "--out", folded, "--workers",
                   max(1, threads // 2), "--families", "trial_base", "trial_radial")

rule original_LAT:
    input:
        CACHE2 / "lat104/observation.json",
        rules.original_response.output,
    output:
        RESULT / "lat104_original/lat_fit.json",
        RESULT / "lat104_original/trial_base_residual.fits",
        RESULT / "lat104_original/trial_radial_residual.fits",
    run:
        run_python(NU, "fermi_cycle2_fit", "--observation", Path(input[0]).parent,
                   "--folded", Path(input[1]).parent, "--out", Path(output[0]).parent,
                   "--families", "trial_base", "trial_radial")

rule reconstructed_Tracks:
    output:
        RESULT / "neutrinos/dr2_reconstructed_response.json",
    run:
        run_python(NU, "dr2_reconstructed", "--cache", CACHE1, "--out", Path(output[0]).parent,
                   "--draws", 700000)

rule Fermi_modern_benchmark:
    input:
        CACHE2 / "response_lat04/fold.json",
        CACHE2 / "lat04/observation.json",
    output:
        RESULT / "validation/lat_v3_isotropic.json",
    run:
        run_python(NU, "fermi_cycle2_response_validation", "--observation", Path(input[1]).parent,
                   "--model", Path(input[0]).parent / "isotropic/prediction.fits",
                   "--spectrum", ISO, "--out", output[0])

rule Fermi_historical_check:
    input:
        HIST_MAPS / "benchmark_source_maps.fits",
    output:
        RESULT / "validation/historical/historical_caldb_audit.json",
    run:
        run_python(FERMI, "fermi_historical_audit", "--archive", HIST_ARCHIVE,
                   "--prior", HIST_MAPS, "--out", Path(output[0]).parent)
