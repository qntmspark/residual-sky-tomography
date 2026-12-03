# Reproduce the v0.5.0 publication

Use the bundled lock with Python 3.12 and one OpenBLAS thread. The reviewer ZIP includes the fitted count inputs, the aligned CO tracer, the four native TeV component arrays and their validation receipts. The figure ZIP contains the compiled figure PDFs and PNGs. Check both archives with their embedded SHA-256 manifests before running the recipes.

~~~sh
python -m pip install -r requirements-lock.txt -e .
export OPENBLAS_NUM_THREADS=1
python scripts/plot_publication_figures.py --only 3 4 6 --out regenerated
python scripts/write_publication_values.py
python scripts/verify_release_profiles.py --refit --out paired.json
python scripts/lat_release_attribution.py --sample results/final/profiles/early --epoch early --out early.json
python scripts/lat_release_attribution.py --sample results/release/late --epoch late --out late.json
python scripts/lat_release_attribution.py --sample results/release/late --epoch late --level 2048 --refined-components results/validation/refined_components.npz --refinement-receipt results/validation/late_refinement.json --out late-refined.json
mkdir -p refinement
cp results/validation/refined_components.npz refinement
python scripts/lat_validate_refinement.py verify --out refinement
python -m pytest -q tests/test_release_profiles.py tests/test_validation_science.py tests/test_publication_revision.py tests/test_publication_figures.py
~~~

Use --alternatives figure-trials to render the three regional layouts and the shared absolute scale version of the TeV projections. Use --verify-frozen in the full repository to carry forward the baseline figure PDFs and PNGs after checking their exact hashes.

Figure 3 sums observed and conventional fitted counts over the 16 reconstructed-energy channels before forming the signed Poisson residual. Model preference is computed separately in each native count cell and fine energy channel. The native masked support, paired global totals, regional sums, and energy-by-longitude decompositions are verified for early and late data. [Regional receipt](../results/publication/regional_lat.json)

## Recompute the native gamma-ray maps

Use the calibrated conventional density cube from the production cache and the pinned HERMES build with the cylindrical DRAGON2 reader corrections. Set the runtime data path to the production HERMES data directory and make the corresponding pyhermes module importable. The four component files are computed independently with the same density, energy, gas setup and observing position. The older hadronic NSIDE 64 inputs used for comparison are the production cache's cycle4/bank/calibrated_base_coarse 1 TeV maps. Generate the two IC NSIDE 64 comparison runs with the same settings as the final panels. Place CMB under $coarse/cmb and ISRF under $coarse/isrf.

~~~sh
for channel in hadronic_hi hadronic_h2 inverse_compton_cmb inverse_compton_isrf; do
  python scripts/hermes_transport_maps.py --density "$density" --out "$native/$channel" \
    --energy 1000 --channels "$channel" --nside 128 --cache 48 48 24 \
    --los-steps 360 --observer-kpc 8.3 --co-profile published_2023
done
python scripts/plot_publication_figures.py --only 6 --cache "$cache" \
  --native "$native" --native-coarse "$coarse" --out regenerated
~~~

The capture step verifies the density hash against the calibrated production receipt, the four FITS checksums, the emitted energy coordinate and units, as well as the integrated difference to the NSIDE 64 comparison. HERMES applies its native inverse-Compton line-of-sight integrator. The 360-step option applies to the hadronic integration exposed by this binding. Figure 6 uses intrinsic \(E^2 I_\gamma\) before attenuation or detector folding. Its two scales are both absolute. The Mollweide midpoint sum uses equal raster solid angles and must match each native integral to 0.1 per cent. [Native emission receipt](../results/publication/gamma_native.json) · [Projection receipt](../results/publication/gamma_projection.json) · [Production setup](reproduction.md) · [v0.4.0 reproduction](revision-reproduction.md)

## Rebuild the manuscript

Extract the LaTeX ZIP to a separate directory and build main.tex, supplement.tex and letter.tex from its root. The MNRAS class and every PDF figure are included. The review figure PDF is distributed separately. The original spectral comparison is Supplementary Figure S3 and the early and late contrast sums are Supplementary Table S6.
