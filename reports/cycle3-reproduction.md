# Reproduce Cycle 3

Use native Linux storage for raw archives, response products and propagated
particle grids. The working layout inherits the Cycle 2 products and raw
weeks 010–113. The Cycle 3 LAT extension adds 158 weeks. The four download
manifests provide the NASA member URLs, lengths and SHA-256 values. Use the
existing Cycle 2 reproduction steps for the matched 4FGL DR4 v32 XML,
extended spatial models, isotropic spectrum, archived physical templates,
HEALPix gas surveys and the legacy transport-model checkpoints.
[Cycle 2 reproduction](cycle2-reproduction.md) ·
[LAT manifest directory](../data/manifests/) ·
[FSSC data products](https://fermi.gsfc.nasa.gov/ssc/data/access/lat/lat_data_products.html).

## Software

The analysis ran on native Ubuntu under WSL with Python 3.12.16,
NumPy 2.5.5, SciPy 1.17.1, Astropy 8.0.3, astropy-healpix 2.0.1,
Matplotlib 3.11.2, pandas 3.1.1, Snakemake 9.27.2 and pytest 8.4.2.
The separate official Fermitools environment used version 2.5.1
with P8R3_SOURCE_V3 and P8R3_CLEAN_V3. SkyLLH 26.1.0 appears in
the research environment. The public IceTracks integration applies
the collaboration's tabulated smearing directly. The source commits
are DRAGON2 `cd588707fe03c76f19bda1b8092e136dcbe3fe90` and HERMES
`6ef9144308d189bf76c44ea5bf98e4f62be06c16`. Use the Cycle 2 input
ledger for build flags, release archives and checkouts. The additional
HERMES patches and build log are part of the Cycle 3 research record.
[Propagator and runtime checksums](../data/manifests/cycle2-propagation-inputs.json) ·
[HERMES build and test evidence](../results/cycle3/hermes/).

```bash
export RST_RESEARCH_CACHE=/path/to/native/research
export PYTHONPATH="$PWD/src"
export OPENBLAS_NUM_THREADS=1
b="$RST_RESEARCH_CACHE"
o="$b/cycle2"
n="$b/cycle3"
py="$b/mamba/envs/neutrinos/bin/python"
mamba="$b/bin/micromamba"
fermi="$b/mamba/envs/fermi"
"$b/mamba/envs/neutrinos/bin/snakemake" -s Cycle3.smk --cores 14
```

The checked workflow covers extended acquisition, selected event and
livetime stacks, primary Fermitools folds, atlases and regional
comparisons, exact released-model graph calibrations, the HERMES
correction and the native foreground factorial. Rebuilding requires
the specified pre-existing Cycle 2 paths. Large event, exposure,
source-map and emission cubes are regenerated on the native volume.
Compressed derived atlases are not required for rebuilding the folds.

## Calibrated transport and angular convergence

Run `dragon_cycle3_calibration.py` with `--dragon` pointing to the pinned
DRAGON2 source and build, `--archive` to the released Base model input ZIP,
`--measurements` to the AMS/Voyager input directory,
`--old` to the original DRAGON2 cases, `--work` to the native
output directory for propagated grids and `--out` to the report folder.
Consult `--help` for available runtime arguments. Run it again in a separate work directory with
`--refine` pointing to the first-stage `calibrated_propagation.json`.
The two result records store all applied parameter values, prior targets,
held-out residuals and input/output hashes. The low-energy photon
predictions use the original HERMES observer radius and two hadronic
channels, the published CO conversion, 360 LOS steps and a
48 × 48 × 24 cache. Use the energy grid in each emission recipe.

`run_cycle3_foregrounds.sh` produces the native-resolution and
64/128/256 comparisons. For a finer conventional H₂ run, reuse the
`molecular_nside256_full` emission recipe at NSIDE 512 or 1024 and write
`emission/molecular_nside512_full` or `emission/molecular_nside1024_full`.
Pass `--groups resolution_512` or `--groups resolution_1024` to
`lat_cycle3_foregrounds.py project` and fold the selected groups using
`fermi_cycle2_fold.py --only` on the two-year observation. Run `fit`
again with every comparison cube. For the projection convergence check, repeat with the groups
`resolution_512_area8`, `resolution_1024_area8` and
`resolution_1024_area4`. These integrate equal-solid-angle points
inside each 0.25° CAR pixel. Fold all three through the same IRF.
The calibrated GeV H I and H₂ groups
are projected with `--groups calibrated_base_hi calibrated_base_h2
calibrated_radial_hi calibrated_radial_h2`. Fold them separately for
each period. Add the same period's four source/background responses and
released Base inverse-Compton and bremsstrahlung count cubes when
creating the calibrated comparison. Pass the reference source mask to
`lat_cycle3_atlas.py`. The original and refined high-energy files use
the different sampling shown in their respective emission recipes.
[Cycle 3 emission recipes](../results/cycle3/emission/).

## Independent checks

| Analysis | Executable and inputs |
|---|---|
| LAT selection and matched response | Run `lat_cycle3_selections.py` in the Fermitools environment with `--observation "$n/lat262"`. Run `lat_cycle3_tile_validation.py` with the Cycle 2 two-year observation, released folds and model XMLs. |
| Bright point sources | Run `lat_cycle3_sources.py prepare` using the matched 4FGL source models. Fold the prepared source groups using the observation-specific Fermitools response, then fit the groups plus selected individual and bracketed spectra. |
| Conditional transport contrasts | Run `lat_cycle3_transport_uncertainty.py` on the corrected released Base LAT atlas and the two-year factorial responses, with 160 draws per generating world. |
| Graph validation and physical holdouts | Use `graph_cycle3_refit.py` with the archived graph operators and declared atlas. Free spectral amplitudes with `--spectral hadronic_bands` and use `--stress-atlas` for the alternate family. Run `graph_cycle3_epochs.py`, `graph_cycle3_controls.py` and `graph_cycle3_model_holdout.py` with the archived graph directory, surveys and response inputs named by `--help`. The holdout uses 320 observations per physical model. |
| Paired simulation classifier | Run `graph_cycle3_classification.py` using the frozen Cycle 2 graph simulation inputs and the separately folded alternate sky. |
| IceTracks-DR2 | Retrieve the public Dataverse release and verify the original manifest. Supply the parent folder of `dr2` to `dr2_cycle3_response.py` and each model's physical H I/H₂ neutrino FITS pair. The two original-model integrations use 250,000 and 900,000 proposals per detector class with seeds 17053 and 19383. Run `lat_cycle3_hadronic_profile.py` on the two-year regularized CO comparison, then `dr2_cycle3_likelihood.py --draws 800` on both integrations and that profile. |
| WCDA and populations | Run `cycle3_populations.py --draws 180` with the published WCDA source tarball, flux table and original radial-CO hadronic projection. |
| KM2A geometric comparison | Download `https://arxiv.org/src/2305.05372v2` and verify SHA-256 `9dbb374e16f14a6c925f4402a149cd2d30e3694a7650cad7ad591b3127366ce1`. Pass it to `lhaaso_cycle3_km2a.py` along with `results/archival/lhaaso_km2a_spectrum.csv` and `results/cycle2/physical/high_energy_xco`. |

The official WCDA source archive is
[arXiv:2411.16021v4](https://arxiv.org/src/2411.16021v4).
The official IceTracks event and instrument release is
[Harvard Dataverse](https://doi.org/10.7910/DVN/MMIIZA).
Published flux/covariance assumptions remain method-specific.
Raw collaboration event files are retrieved separately.

## Calibrated high-energy consistency checks

Generate two NSIDE 32 gamma-ray and neutrino map pairs with
`hermes_transport_maps.py` from the second-stage calibrated
conventional and radial DRAGON2 FITS grids. Follow the energy and LOS
settings in the `refined_high_*` emission manifests. The photon
maps use attenuation and the same published radial CO conversion.
A separate `dr2_cycle3_response.py` integration uses 350,000
draws per detector and seed 630418 with the two calibrated neutrino
input pairs. Run `lat_cycle3_hadronic_profile.py` on the calibrated
five-year folds using `--families calibrated_base calibrated_radial`.
Pass the resulting profile, response NPZ, WCDA and KM2A masks and
the emission folder to `cycle3_calibrated_consistency.py`. The four
IceTracks morphology panels are generated separately by
`plot_cycle3_tracks_morphology.py` using the 900,000-draw original
response.

## Product verification and manuscript

With patched HERMES importable, run `python -m pytest -q`. The
manufactured runtime regression is skipped if the optional binding is
absent. Run `scripts/audit_cycle3_products.py` with the research Python
to verify each FITS extension checksum, component sums, fitted masks,
residual arithmetic, exact epoch addition and all Cycle 2 artifact
hashes. Add `--native-emission "$n/emission"` to verify the large maps
against their committed recipes. The product ledger records Git's
normalized LF bytes for text files.

The manuscript requires the official MNRAS LaTeX class. At the
repository root run `python scripts/write_cycle3_tex.py`, then compile
`cycle3.tex` in `manuscript/` with the other two Cycle 3 TeX sources
and a standard installation of the journal template. The vector
figure PDFs remain in the original relative paths. The evaluated
paper uses data generated by the scripts above.
[MNRAS author resources](https://academic.oup.com/mnras/pages/general_instructions).
