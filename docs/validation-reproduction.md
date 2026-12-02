# Validation-release reproduction

Use Python 3.12 with the supplied environment lock. Run the commands from the checkout or the extracted reviewer archive. Use one OpenBLAS thread for the published solver check.

~~~sh
python -m pip install -r requirements-lock.txt -e .
export OPENBLAS_NUM_THREADS=1
python scripts/verify_release_profiles.py --refit --out paired-check.json
python scripts/lat_release_attribution.py --sample results/final/profiles/early --epoch early --out early-attribution.json
python scripts/lat_release_attribution.py --sample results/release/late --epoch late --out late-attribution.json
python scripts/lat_validate_refinement.py verify --out results/validation
python scripts/plot_release_figures.py --only 3 --out figures
python -m pytest -q tests/test_release_profiles.py tests/test_validation_science.py
~~~

In PowerShell, use `$env:OPENBLAS_NUM_THREADS = '1'`. The archived paired-fit validator keeps separate tolerances for the independently optimized cells and for maps evaluated at recorded amplitudes. Each epoch's Shapley receipt retains all sixteen fits and their active-bound indications. The compact additional response archive contains six changed detector templates. It reuses the same late counts, masks, nuisance columns, IC and other archived terms.

## Native and figure workflows

Use the pinned dependencies and acquisition steps in [the production recipes](reproduction.md) and [the Cycle 4 input manifest](../data/manifests/cycle4-inputs.json). Run `scripts/hermes_validation_refinement.py` in the pinned HERMES environment for each of base and radial and for H I, original H2, and constant CO. Preserve the previous radiative cubes and set `--out` to the native staging directory's `native` subdirectory. The new angular tier replaces the CAR sky only within two degrees of the plane. Run `scripts/lat_validate_refinement.py fold` with Fermitools 2.5.1 and `capture` with the analysis environment, both using that staging directory. The physical settings and data are documented by the original HERMES/LAT receipts and the new component provenance.

The native event check opens the original selected weekly event combinations. It compares the pair of event IDs and hashes the input FITS without archiving event-level records.

~~~sh
python scripts/validate_epoch_events.py --cache /path/to/native/cache --out epoch-events.json
python scripts/plot_validation_figures.py --cache /path/to/native/cache --wcda /path/to/wcda-source --out figures
~~~

The WCDA and KM2A mask archives come from the two releases linked in the input manifest. Obtain them by version and verify the recorded SHA-256. For the joint population scenario run `scripts/cycle3_populations.py` with 180 draws, the published WCDA mask and flux table, and the original radial-CO projection at `results/cycle2/cross_instrument/wcda_xco/lhaaso_original_models.csv`. Its additional compact output stores the model's joint intensity draws, including their cross-energy dependence. The curated reviewer archive focuses on the principal LAT and attribution calculations. The main figures apart from Figure 3 use the larger native banks or cited observational inputs. The hosted workflow checks archived values, count closure and mathematical regressions on compact files.
