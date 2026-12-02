# Reproduction

## Portable detector-space analysis

Use CPython 3.12 and extract the reviewer ZIP into an empty directory, or run from the repository root. The response banks contain observations binned on the native 16 × 24 × 180 CAR grid, a mask, source and diffuse detector means, and template labels. They do not require Fermitools or an observation download.

```sh
python -m pip install -r requirements-lock.txt -e .
OPENBLAS_NUM_THREADS=1 python scripts/verify_release_profiles.py --refit --out verification.json
python scripts/plot_release_figures.py --only 3 --out regenerated-figures
python -m pytest -q tests/test_release_profiles.py
```

On PowerShell, set `$env:OPENBLAS_NUM_THREADS = '1'` before the Python commands. Omit `--refit` for the lightweight archived closure and gate checks. The independent refit reproduces both early source-retained endpoints at both levels as well as the early full and disjoint late fits. The checks compare per-cell contributions, model minima, refinement, counts and hashes. Cells reconstructed directly from archived coefficients must agree within 10⁻⁹ deviance units. Independently optimized cells allow up to 0.002 deviance units for cross-platform numerical drift. Global contrasts must agree within 10⁻⁶. Figure 3 is portable. Native inputs supply the remaining new main figures.

The package contains a SHA-256 inventory. Verify each listed member before using it. The [LaTeX source archive](../submission/release/MNRAS_LaTeX_Source.zip) includes compilation instructions and its own independent figure PDFs. Unpack to an empty directory and run `tectonic main.tex`, `tectonic supplement.tex`, `tectonic figure_review.tex` and `tectonic letter.tex` separately, or use latexmk with pdfLaTeX.

## Native regeneration

1. Use Linux or WSL2 native storage. Choose a scratch path outside the checkout and use the [Cycle 2](../reports/cycle2-reproduction.md), [Cycle 3](../reports/cycle3-reproduction.md), [Cycle 4](../reports/cycle4-reproduction.md) and [previous final-cycle](../reports/final-reproduction.md) instructions for pinned DRAGON2, HERMES, Fermitools, public data and response banks. See the [manifest directory](../data/manifests).
2. Enter the Fermitools environment and run `python scripts/lat_release_fold_late.py --cache /path/to/cache`. This completes the four calibrated constant-CO predictions and independently folded alternate IC using the disjoint late SOURCE sample.
3. Run the profile commands below. Use the requirements in the current repository for the portable Python programs.

```sh
export OPENBLAS_NUM_THREADS=1
python scripts/lat_final_profile.py --cache /path/to/cache --sample late --with-co --kinds calibrated --profiles nominal physical_mixture gas_and_spectral --archive run/late/response_bank.npz --out run/late
python scripts/lat_release_attribution.py --early results/final/profiles/early --out run/early_attribution.json
python scripts/plot_release_figures.py --cache /path/to/cache --wcda /path/to/wcda-v4-source.tar.gz --out run/figures
```

For native outputs use the exact input version and digests recorded in the manifests. Observatory masks and original archives are retrieved from their cited homes. Large public inputs, regenerated FITS, intermediate files and reference-paper page images remain outside the portable archive. Regression CI uses small fixtures and archived detector checks. Native DRAGON2/HERMES, instrument responses, and scientific simulations have distinct execution records.
