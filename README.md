# Residual-Sky Tomography

The [Cycle 4 research record](reports/cycle4.md) presents the controlled
foreground fits, physical-model holdouts, matched photon measurements
and public track response. The [MNRAS manuscript](manuscript/cycle4.pdf),
[claim ledger](reports/cycle4-claim-evidence.csv) and
[reproduction guide](reports/cycle4-reproduction.md) accompany the
archived results.

Research pilot for Galactic gamma-ray and neutrino residual analysis. The
[research status](reports/research_status.md) lists executed results and the
open scientific gates. The [manuscript audit](reports/manuscript_audit.md)
covers all 46 equations and the figures and tables of the June 2026 draft.
The [literature review](literature/literature_review.md) and
[novelty matrix](literature/novelty_matrix.csv) identify related work.

## Run the Python analyses

Python 3.12, curl, and an external data cache are required. The HERMES, KRAγ,
IceTracks, and HI4PI files together require several GB. The cache environment
variable below can point to an existing directory. Keep the raw archive files
in the cache and cite their original releases.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -c requirements-lock.txt -e '.[test]'
export RST_CACHE=/path/to/astronomical-data-cache
export OPENBLAS_NUM_THREADS=1
python scripts/acquire.py cascade --cache "$RST_CACHE"
python scripts/acquire.py kra --cache "$RST_CACHE"
rst-cascade --release "$RST_CACHE/icecube2023/Public_Release" --kra "$RST_CACHE/kra" --out results/reproduction/icecube2023_fits.json
python scripts/cascade_diagnostics.py --release "$RST_CACHE/icecube2023/Public_Release" --out results/reproduction
python scripts/lhaaso_km2a.py --mode km2a --cache "$RST_CACHE" --out results/archival
python scripts/lhaaso_km2a.py --mode wcda --cache "$RST_CACHE" --out results/archival
python scripts/graph_pilot.py --config configs/graph_pilot.json --out results/synthetic
python scripts/graph_sweep.py --base configs/graph_pilot.json --sweep configs/graph_sweep.json --out results/synthetic
python -m pytest -q
```

On Windows PowerShell, activate `.venv\Scripts\Activate.ps1` and set
`$env:RST_CACHE`. Use WSL or native Linux for SkyLLH and Fermitools.
The Fermi Science Support Center counts benchmark, 3C 279 likelihood
comparison and Galactic LAT pilot use Fermitools 2.5.1.

```bash
python scripts/acquire_survey.py benchmark --cache "$RST_CACHE"
python scripts/acquire_survey.py fermi --cache "$RST_CACHE"
# In the activated Fermitools environment
bash scripts/fermi_counts_benchmark.sh "$RST_CACHE/benchmark" "$RST_CACHE/benchmark-run"
bash scripts/fermi_likelihood_benchmark.sh "$RST_CACHE/benchmark" "$RST_CACHE/fermi-fit"
bash scripts/fermi_pilot.sh "$RST_CACHE/fermi" "$RST_CACHE/fermi-run"
# In the project's Python environment
python scripts/fermi_products.py benchmark --archive "$RST_CACHE/benchmark" --run "$RST_CACHE/benchmark-run" --out results/reproduction
python scripts/fermi_products.py pilot --run "$RST_CACHE/fermi-run" --out results/archival
python scripts/fermi_fit_products.py --archive "$RST_CACHE/benchmark" --run "$RST_CACHE/fermi-fit" --out results/reproduction
```

The LAT likelihood benchmark regenerates source maps from the archive's
fitted XML, binned exposure, livetime cube and counts cube. Run it on the
native Linux filesystem for faster FITS writes. To repeat the two fits after
map generation, append `--reuse-source-maps` with the same inputs. Three
anchors differed beyond the chosen tolerance. The Galactic pilot processes
four mission weeks using the matching weekly spacecraft histories.

```bash
python scripts/acquire.py dr2 --cache "$RST_CACHE"
python scripts/dr2_inventory.py --data "$RST_CACHE/dr2" --out results/reproduction/dr2_inventory.json
# Use a Linux Python environment with skyllh==26.1.0 for this benchmark.
python scripts/dr2_benchmark.py --data "$RST_CACHE/dr2" --out results/reproduction/dr2_ngc1068.json
python scripts/dr2_observable_modes.py --data "$RST_CACHE/dr2" --cascade "$RST_CACHE/icecube2023/Public_Release/MainResult" --kra "$RST_CACHE/kra" --out results/forecasts/dr2_ra_transfer.json
python scripts/acquire_survey.py gas --cache "$RST_CACHE"
python scripts/acquire_survey.py planck --cache "$RST_CACHE"
python scripts/acquire_survey.py hess --cache "$RST_CACHE"
python scripts/acquire_survey.py hawc --cache "$RST_CACHE"
python scripts/tracer_graph.py --cache "$RST_CACHE" --out results/archival/tracer_graph
python scripts/acquire.py hermes --cache "$RST_CACHE"
python scripts/hermes_lhaaso.py --cache "$RST_CACHE" --results results/archival
python scripts/plot_lhaaso_hermes.py --results results/archival
```

The [manifest](data_manifest.yaml) records the releases and links to
per-file provenance. The [claim ledger](claim_evidence_matrix.csv) ties
numerical statements to outputs. Use the dated [limitations](reports/limitations.md)
and [decision log](reports/decision_log.md) when interpreting them.

## Cycle 2

The [Cycle 2 research record](reports/cycle2.md) describes the production
LAT fits, DRAGON2–HERMES model generation, held-out graph experiments
and reconstructed neutrino response. The [Cycle 2 reproduction guide](reports/cycle2-reproduction.md)
documents the environments, workflow and original foreground calculations.

## Cycle 3 research

The [research report](reports/cycle3.md) summarizes the five-year Fermi-LAT
atlas, controlled diffuse-foreground experiments, constrained graph
calibration and conditional multimessenger checks. The
[working MNRAS manuscript](manuscript/cycle3.pdf),
[reproduction guide](reports/cycle3-reproduction.md) and
[claim-evidence matrix](reports/cycle3-claim-evidence.csv) link to the
archival results and numerical tests.
