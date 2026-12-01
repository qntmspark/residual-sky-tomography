# Cycle 4 reproduction

The repository starts from the preserved Cycle 3 research at
92941e9333fc7c839618d462efa2030ac0c040a8. Use a native Linux
filesystem. Budget about 75 GB for the documented raw and previous
checkpoint data and at least 60 GB of additional scratch storage for
the new radiation and LAT response products. Rendering and catalog
folding are CPU-bound. An end-to-end run is measured in hours and
may take considerably longer on a laptop. The production runs used a
native environment with 14 logical CPUs and 15 GiB of addressable
memory. Limit concurrent HERMES jobs where several native high
resolution maps share the same host.

## Public inputs and runtimes

1. Follow the Cycle 2 and 3 guides to acquire the weekly Fermi photon
   and spacecraft FITS, version 32 catalog XML and matching extended
   source archive, published DRAGON2 grids, runtime gas data, released
   lepton maps and the IceTracks observations and response. Verify the
   corresponding SHA-256 ledgers. Make sure the Cycle 3 observation,
   response, bright-source and calibrated propagation paths named in
   those guides are available under the new native cache. Build the
   pinned HERMES source with the Cycle 3 origin, radial-domain and
   test-anchor corrections.
2. Use Fermitools 2.5.1 with its P8R3 SOURCE and CLEAN front/back and
   PSF-specific response and isotropic templates. The separately
   installed research Python is 3.12.16 with NumPy 2.5.5, SciPy 1.17.1,
   Astropy 8.0.3, astropy-healpix 2.0.1, pandas 3.1.1, Matplotlib 3.11.2
   and Snakemake 9.27.2. The ancillary parsers use lxml 6.1.1 and
   composition-resolved neutrino yields use aafragpy 2.0.3.
3. Run the acquire_additional Snakemake target for the seven public
   cosmic-ray inputs and two survey mask archives. The script checks
   binary files against the research-run digests. It also checks
   canonical digests of the parsed HTML tables because web rendering
   metadata can change. Its receipt records the exact files used.
4. The WCDA v4 arXiv source archive is saved as lhaaso/wcda-source
   beneath the public archive root. The KM2A v2 archive is saved as
   cycle3/lhaaso/km2a-source-v2.tar.gz beneath the research cache and
   verified against its Cycle 3 checksum.

[Cycle 2 reproduction](cycle2-reproduction.md) ·
[Cycle 3 reproduction](cycle3-reproduction.md) ·
[Cycle 4 input manifest](../data/manifests/cycle4-inputs.json) ·
[Nuclear input record](../results/cycle4/nuclei/nuclear_validation.json) ·
[Standalone HERMES regression](hermes-reproduction-cycle4.md).

## Run the main LAT study

```bash
export RST_RESEARCH_CACHE=/native/research
export RST_ARCHIVE_CACHE=/native/public-archives
export PYTHONPATH="$PWD/src"
export OPENBLAS_NUM_THREADS=1

b="$RST_RESEARCH_CACHE"
py="$b/mamba/envs/neutrinos/bin/python"
"$b/mamba/envs/neutrinos/bin/snakemake" -s Cycle4.smk --cores 14 production
```

The rule invokes run_cycle4_lat.sh. That driver creates full-longitude
observations, PSF and CLEAN responses, catalog predictions, and the
common HERMES bank. It applies the same numerical gate configuration
to both the full and source-retained likelihoods. It then writes the
matched-region analysis and a source-bank archive for independent
refits. It is possible to run each executable directly to distribute
the costly phases or restart only failed work. Use --help for the
path arguments. Every folded bank member has a recipe in native
storage, including the input density digest, angular and energy grid,
LOS and CO prescription, and the emitted map hash. Re-running in
the same paths validates the resolution and model recipe before
accepting a cached result.

The common bank uses equal-solid-angle 8 by 8 subpixel projection
onto a 0.25 degree CAR grid. The intermediate support extends to
25 degrees from the plane. The finer level substitutes NSIDE 1024
for the molecular component within 8 degrees and NSIDE 256 for the
atomic component within 10 degrees. Outside these bands the same
intermediate NSIDE 512 and 128, respectively, are reused. Both
levels use NSIDE 64 away from the intermediate support. The
high-angular pilot started with uniform NSIDE 512 for atomic gas and
was revised before any production contrast was fitted due to its
measured runtime. The absolute and relative contrast criteria were
fixed before the fits and apply to the implemented adaptive change.
[Production criteria](../configs/cycle4/production.json).

## Follow-up studies

| Stage | Reproduction |
|---|---|
| Older-resolution LAT selection and epoch control | Run lat_cycle4_resolution_control.py in Fermitools, then lat_cycle4_production.py with --nside 64 and --cases calibrated_base calibrated_radial. Retain the same observation catalog and separated point-source responses. |
| Spatial inference | Reuse the released HI and CO graph operators documented by Cycle 2. Run the graph_holdout and epoch_tails targets for physical model generalization and split calibration. For the cross-power graphic use graph_cycle3_epochs.py with the calibrated atlas filenames supplied through --families. |
| Foreground worlds and profile tests | Run the discrepancy Snakemake target. Run lat_cycle4_profile.py with the same two-year atlases and factorial folded files to reproduce the physically varied nuisance terms. |
| Nuclear source validation | Run cr_cycle4_validation.py for the two Cycle 3 refined grids, then the nuclei target using the same measurement releases. The six high-energy injection recipes are generated from the archived DAMPE splits without the gamma-ray likelihood. |
| All-particle knee comparison | Run cr_cycle4_knee.py with the refined anchors and the six high-energy grids. The archived record gives the published fitted shape parameters and the isotope inventory used for each model. |
| Flavor table and physical tracks | Run the high_energy target with the pinned HERMES runtime and aafragpy version. Its driver renders photon and Earth-muon-flavor maps, folds three true-energy decades and compares the two survey spectra and physical track forecasts. The independent integration seeds are 82034 and 31024 for the anchors and 370519 for the propagated ensemble. |
| Conditional tracks | Run track_conditioning using both independent Cycle 3 integrations. Run dr2_cycle4_scenarios.py with the flavor-resolved response matrices and photon normalization. The observed reconstruction grid is unchanged before pooling. |
| Matched photon geometry | lat_cycle4_allsky.py uses 262 archived weekly products and original good-time selection for the full longitude tiles. lat_cycle4_matched.py builds their separate catalogs and compares the selected LAT and published TeV amplitudes. Use --level 64 for the older-resolution check. Supply --spectrum with tev_nuclear_scenarios.json to recreate the matched spectra. |

## Independent verification and manuscript

Run the committed pytest suite in a clean checkout. The optional
HERMES regression uses the pinned runtime build. Run
verify_cycle4_products.py from the checkout after installing the research
requirements. It checks the artifact manifests and reproduces the
two-year controlled foreground profiles, five-year SOURCE Poisson
deviances, the production acceptance counts and the public-track
forecasts. This check uses the committed detector arrays and tables.
Regenerating particle grids and Fermitools products uses the native
workflow above.

An independent export of the fine-response release refit all 24 full
and retained SOURCE designs with maximum deviance difference
3.43e-5. It also reproduced all 36 two-year profile fit deviances,
the component and statistical contrast gate counts, and the physical
track scenarios. The archive validates the 305 Cycle 2 and 134 Cycle 3
product hashes.
[Clean-export verification](../results/cycle4/verification/clean-34b980fbb3b4.json).

Run write_cycle4_tex.py at the repository root. Compile cycle4.tex in
manuscript with the journal's MNRAS LaTeX class. The generated results
macros read only archived numerical outputs. Keep the same results tree
relative to the manuscript. The analysis workflow and PDF are
independently versioned.
[MNRAS author instructions](https://academic.oup.com/mnras/pages/general_instructions).
