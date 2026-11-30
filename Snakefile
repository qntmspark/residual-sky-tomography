import os
from pathlib import Path
import subprocess
import sys

CACHE = Path(os.environ.get("RST_CACHE", "data/raw"))
RELEASE = CACHE / "icecube2023" / "Public_Release"
KRA = CACHE / "kra"

rule all:
    input:
        "results/reproduction/icecube2023_diagnostics.json",
        "results/synthetic/graph_pilot.json",
        "results/archival/lhaaso_km2a_spectrum.json",
        "results/archival/lhaaso_wcda_spectrum.json",

rule cascade_release:
    output:
        RELEASE / "MainResult" / "event_contributions_gp.csv",
    run:
        subprocess.run([sys.executable, "scripts/acquire.py", "cascade", "--cache", CACHE], check=True)

rule kra_release:
    output:
        KRA / "KRA-gamma_5PeV_maps_energies.tuple.npy",
        KRA / "KRA-gamma_50PeV_maps_energies.tuple.npy",
    run:
        subprocess.run([sys.executable, "scripts/acquire.py", "kra", "--cache", CACHE], check=True)

rule cascade_fit:
    input:
        rules.cascade_release.output, rules.kra_release.output
    output:
        "results/reproduction/icecube2023_fits.json"
    run:
        subprocess.run([sys.executable, "-m", "residual_sky.instruments.icecube_cascade",
                        "--release", RELEASE, "--kra", KRA, "--out", output[0]], check=True)

rule cascade_diagnostics:
    input:
        rules.cascade_fit.output
    output:
        "results/reproduction/icecube2023_diagnostics.json",
    run:
        subprocess.run([sys.executable, "scripts/cascade_diagnostics.py", "--release", RELEASE,
                        "--out", Path(output[0]).parent], check=True)

rule graph_pilot:
    input:
        "configs/graph_pilot.json",
    output:
        "results/synthetic/graph_pilot.json",
    run:
        subprocess.run([sys.executable, "scripts/graph_pilot.py", "--config", input[0],
                        "--out", Path(output[0]).parent], check=True)

rule lhaaso_spectra:
    output:
        "results/archival/lhaaso_{instrument}_spectrum.json",
    wildcard_constraints:
        instrument="km2a|wcda"
    run:
        subprocess.run([sys.executable, "scripts/lhaaso_km2a.py", "--mode", wildcards.instrument,
                        "--cache", CACHE, "--out", Path(output[0]).parent], check=True)
