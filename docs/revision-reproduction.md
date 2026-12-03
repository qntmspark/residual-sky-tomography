# Reproduce the v0.4.0 numerical results and figures

Use Python 3.12 and the included dependency lock. Set the BLAS thread count to one for reproducible fits. In PowerShell the equivalent assignment is `$env:OPENBLAS_NUM_THREADS = '1'`.

~~~sh
python -m pip install -r requirements-lock.txt -e .
export OPENBLAS_NUM_THREADS=1
python scripts/verify_release_profiles.py --refit --out paired.json
python scripts/lat_release_attribution.py --sample results/final/profiles/early --epoch early --out early.json
python scripts/lat_release_attribution.py --sample results/release/late --epoch late --out late.json
python scripts/lat_release_attribution.py --sample results/release/late --epoch late --level 2048 --refined-components results/validation/refined_components.npz --refinement-receipt results/validation/late_refinement.json --out late-refined.json
python scripts/plot_mnras_figures.py --only 3 4 7 --out regenerated
python -m pytest -q tests/test_release_profiles.py tests/test_validation_science.py tests/test_publication_revision.py
~~~

The curated archive includes the original paired count banks, the six changed late detector templates, Figure 4 aperture operands, the native NSIDE 32 HERMES intensity slice, the track response tensor and the cited IceTracks-DR2 v3.0 IC86 effective-area file. The area file is redistributed under CC0, with its archive ID and exact SHA-256 in the [input manifest](../data/manifests/dr2-downloads.json). The historical survey masks and reference images are available from their source records or the original attachment set.

Figure 7 uses a boundary-preserving Mollweide display. The projections of the two native equatorial fields share a central RA of 270 degrees. Their equal-solid-angle cells are permuted across the seam. Tessellation draws curved boundaries and repeats the value of each original cell. The validation checks conserve the solid-angle integral, the expected count sum and the native zero row sums for the conditioned field. The displayed angular collapse is separate from the conditional full-stratum likelihood.

For the native figure run, provide the production cache and the WCDA v4 source archive.

~~~sh
python scripts/plot_mnras_figures.py --cache /path/to/cache --wcda /path/to/wcda-v4 --out regenerated --capture-native
~~~

Use `--alternatives /path/to/preview` with Figures 3 and 7 to reproduce the internal layout trials. The full run reads local HERMES and Fermitools products and the published WCDA v4 and KM2A v2 mask archives. [Production recipes](reproduction.md) · [Central-plane refinement](validation-reproduction.md) · [Data availability](../DATA_AVAILABILITY.md)
