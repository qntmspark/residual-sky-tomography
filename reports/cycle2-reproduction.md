# Reproduce Cycle 2

Use the repository root for commands. Use native Linux storage for the
raw archive, propagation outputs, and Fermitools response products.
The checked FY09–FY10 LAT photon and spacecraft input volume is about
13.74 GB. Allow additional working space for source maps. The project
uses publicly available data and runs independently of GALPROP WebRun.

## Environments and released inputs

Create distinct Linux environments for Fermitools 2.5.1 and Python
3.12.16 with this package, Snakemake, SkyLLH 26.1.0, and PyMuPDF.
On Ubuntu the native build used GCC/G++/gfortran, Make, Autoconf,
Automake, Libtool, pkg-config, CMake, Ninja, GSL, CFITSIO, FFTW,
HEALPix C++ and zlib development packages. Record any changes to the
toolchain when comparing derived outputs. [Software and source checksums](../data/manifests/cycle2-propagation-inputs.json).

```bash
export RST_ARCHIVE_CACHE=/path/to/cycle1-archive
export RST_CYCLE2_CACHE=/native/path/to/cycle2
export RST_RESEARCH_PYTHON=/path/to/research/bin/python
export RST_FERMI_PYTHON='/path/to/micromamba run -p /path/to/fermitools python'
export RST_FERMI_ISO=/path/to/iso_P8R3_SOURCE_V3_v1.txt
export PYTHONPATH="$PWD/src"
export OPENBLAS_NUM_THREADS=1

"$RST_RESEARCH_PYTHON" -m pip install -e '.[test]' snakemake PyMuPDF
"$RST_RESEARCH_PYTHON" -m pytest -q
snakemake -s Cycle2.smk --cores 12 --config period=lat104
```

The Cycle 1 README identifies the public source archive and retrieval
commands. The Cycle 2 workflow adds weekly acquisition, actual exposure
and response folding, archived emission comparisons, graph analysis and
the public IceTracks response benchmark. Default interval `lat52` is
the one used for the 5,880-sky simulation study. Setting `period=lat104`
extends the archival fit and graph diagnostics to two years. Use the
ledger filenames below for the exact source paths and checksums.
[First 52 weeks](../data/manifests/lat_weeks_010_061.json) ·
[Second 52 weeks](../data/manifests/lat_weeks_062_113.json).

## Native propagation and radiative transfer

```bash
s="$RST_CYCLE2_CACHE/software"
mkdir -p "$s/hermes_runtime" "$RST_CYCLE2_CACHE/propagation_inputs"
git clone https://github.com/cosmicrays/DRAGON2-Beta_version "$s/dragon2"
git -C "$s/dragon2" checkout cd588707fe03c76f19bda1b8092e136dcbe3fe90
git clone https://github.com/HERMES-SkyMaps/hermes "$s/hermes"
git -C "$s/hermes" checkout 6ef9144308d189bf76c44ea5bf98e4f62be06c16
git clone https://github.com/cosmicrays/hermes-examples "$s/hermes-examples"
git -C "$s/hermes-examples" checkout 5e577beffbe9998eb1517ecde51c76cf99bd2f90

# Download the versioned runtime archive to "$s" as listed in the input manifest.
tar -xf "$s/hermes-data-1.0.0.tar.gz" -C "$s/hermes_runtime"
bash scripts/build_astrophysics.sh dragon2 "$s" "$RST_RESEARCH_PYTHON"
bash scripts/build_astrophysics.sh hermes "$s" "$RST_RESEARCH_PYTHON"
bash scripts/build_hermes_correction.sh "$s" configs/propagation/hermes_dragon2d_grid_origin.patch

"$RST_RESEARCH_PYTHON" scripts/dragon2_models.py \
  --dragon "$s/dragon2" --archive "$RST_ARCHIVE_CACHE/hermes/BaseModel_All.zip" \
  --work "$RST_CYCLE2_CACHE/dragon_runs" --cases ensemble --workers 4

export HERMES_DATA_PATH="$s/hermes_runtime/data"
export PYTHONPATH="$s/hermes_corrected/lib/python3.12/site-packages:$PWD/src"
"$RST_RESEARCH_PYTHON" scripts/hermes_density_check.py \
  --density "$RST_CYCLE2_CACHE/dragon_runs/trial_base/output/model.fits.gz" \
  --out results/cycle2/physical/hermes_corrected_density.json --require-tolerance
bash scripts/run_cycle2_emission.sh "$RST_CYCLE2_CACHE" "$RST_RESEARCH_PYTHON" core
bash scripts/run_cycle2_emission.sh "$RST_CYCLE2_CACHE" "$RST_RESEARCH_PYTHON" convergence
bash scripts/run_cycle2_emission.sh "$RST_CYCLE2_CACHE" "$RST_RESEARCH_PYTHON" ensemble 2
```

The `core` and `ensemble` stages write per-model summaries next to
physical FITS data. Each summary records the density input digest,
energy axis, observer position, interaction choice, resolution, LOS
setting, and per-channel output digest. The high-energy models use the
full input-size CR grids. The LAT trial maps use the reduced grids
reported in the transport manifest. To reproduce the local CR
checks, put the AMS CSVs and Voyager PDF from the checksum manifest
in `$RST_CYCLE2_CACHE/propagation_inputs`, run
`scripts/extract_voyager_tables.py` on the PDF, and pass the resulting
directory to `scripts/cr_observation_check.py --measurements`. The
upstream test log and the changed legacy Dragon2D value are recorded
with the new direct FITS-coordinate regression.

## Original LAT and cross-instrument analysis

Project the six gamma-ray component cubes per family with
`scripts/prepare_original_lat_models.py`. Use the archived LAT model
folder for the common source component XMLs. Fold the new components
with `scripts/fermi_cycle2_fold.py --families trial_base trial_radial`
on `lat104`. For a run sharing the same event count cube, exposure and
energy-dispersion configuration, the four fitted common response
predictions can also be linked from the archived response directory.
Pass the new response folder and the same two family names to
`scripts/fermi_cycle2_fit.py`.

After building the native software, the same two-year sequence is
available as the named target
`snakemake -s Cycle2.smk --cores 12 results/cycle2/lat104_original/lat_fit.json`.
The radial CO variant uses `--co-profile published_2023` for the
molecular gamma, bremsstrahlung and neutrino components. The original
H I and inverse-Compton predictions remain common to that conversion
test. For the held-out transport challenge, generate `hadronic_hi` and
`hadronic_h2` with the same grid and energy sampling as the core LAT
maps for the four case names in `scripts/graph_transport_challenge.py`.
Project and fold those components on the same two-year LAT observation
and pass their response directory to that script.

`scripts/hermes_emission_audit.py` compares the generated photon maps
against the projected release products and makes summed gamma-ray and
neutrino FITS files. `scripts/lhaaso_original_models.py` uses the summed
high-energy maps and public WCDA mask archive. For each matched shape,
pass `--hermes NAME HI_FITS H2_FITS` to
`scripts/dr2_reconstructed.py` using the neutrino products. The reported
right-ascension information uses per-template normalized track
predictions in 10–100 TeV true energy.

The MNRAS working draft uses the official class from the MNRAS template
archive. Generate its values with `scripts/write_cycle2_tex.py` using
the matching period and run a LaTeX engine in `manuscript/`.
[MNRAS author resources](https://academic.oup.com/mnras/pages/general_instructions).

Run `scripts/audit_cycle2_products.py` with the research Python
to check the counts, component sums, signed residuals, FITS
coordinates and channel checksums, and regenerate the
[derived-product ledger](../data/manifests/cycle2-derived-products.json).
