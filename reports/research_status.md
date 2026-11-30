# Research status through 30 November 2026

The first execution cycle reproduces IceCube's public Galactic-plane fits,
validates the public track point-source benchmark, produces LAT count and
exposure maps, fits released LHAASO measurements, and tests the proposed
graph statistic on held-out synthetic observations. It also builds
graphs from actual atomic and molecular gas maps. The scientific gates for
an MNRAS submission remain open.

## Executed observations and reproductions

### IceCube cascades

The public archive yielded 59,592 event rows with shared indices and a
template-specific spatial, scrambled-spatial and energy ratio on each row.
The reproducible fit uses a concave score root and an independent likelihood
optimizer. All three test statistics agree with the archive to 0.01, all
three best-fit event counts to 0.1, and all three flux normalizations to
within 1% of the published Table 1.

| Template | Fitted events | Bias-corrected events | TS | Released-histogram p | Nominal 95% trial-count interval | Flux normalization |
|---|---:|---:|---:|---:|---:|---:|
| Fermi-LAT π⁰ | 748.043 | 671.136 | 22.1887 | 1.2593e-6 | [1.1672e-6, 1.3568e-6] | 2.1680e-11 |
| KRAγ5 | 275.646 | 242.900 | 19.0560 | 6.1267e-6 | [5.8497e-6, 6.4133e-6] | 0.54528 × model |
| KRAγ50 | 211.136 | 184.794 | 15.5625 | 3.7223e-5 | [3.6536e-5, 3.7920e-5] | 0.36824 × model |

The π⁰ entry is the sky-integrated, per-flavor \(E^2dN/dE\) at 100 TeV in
TeV cm⁻² s⁻¹. All p-values are local. Intervals refer to finite trial counts
within the released histogram convention. They do not include background
systematics or the sensitivity to the bin edge, which is recorded separately.
See [the results](../results/reproduction/icecube2023_fits.json) and [Science Table 1](https://arxiv.org/html/2307.04427#S0.T1).

The observed KRA contrast correlation is 0.9715. The restricted conditional mixture
has TS 22.5613, a gain of 0.3726 over π⁰ alone. Its pure limits return the single-template
likelihoods exactly. Joint scramble trials and mixture injection calibrations
are absent, so the mixture's numerical gain carries no calibrated preference
or flux decomposition. [Likelihood derivation](cascade_likelihood.md).

The [response figure](../results/reproduction/icecube2023_response.pdf) uses
released detector effective areas, opening-angle quantiles and angular-error
coverage. The [map figure](../results/reproduction/icecube2023_ts_contributions.pdf)
shows the three template-conditioned TS contributions and the one released
scramble. The numerical product validates each pixel against its equatorial
RING index. The three released map integrals are 22.143, 19.006, and
15.518, about 0.044–0.050 below the corresponding event-level test
statistics. The integrals are recorded as released. Both energy response
histograms have aggregate row normalization within 2.3e-16 of unity.
The Fig. 4 scan's 196,608 coordinates verify equatorial RING NSIDE 128.
The Fig. S9 acceptance-weighted templates have the same pixel count.
All nine integrate to unity within 3.8e-10. The Fig. S2 declination
histogram sums to 59,592 data events. The ledger also records the Fig. S1
component totals and the Fig. S12 tabulated sensitivities and upper limits.
[Diagnostics](../results/reproduction/icecube2023_diagnostics.json).

### IceTracks-DR2

The corrected third release contains 1,643,355 track candidates and
4,963.37 days of summed uptime across 14 seasons. All supported joint
smearing groups integrate to unity within 3.3e-10. Zero-mass placeholders
can contain zero-width cells. No such cell carries positive mass.
The IC86 area table ends at log10(E/GeV) = 8.7, as required by the versioned fix.
[Response inventory](../results/reproduction/dr2_inventory.json).

The public SkyLLH NGC 1068 tutorial was reproduced to its printed precision
with 79.5473 fitted events, spectral index 3.20155, and TS 28.76716. This is
the public tutorial from the corrected release. Its target differs from the
collaboration's internal benchmark. [Benchmark](../results/reproduction/dr2_ngc1068.json),
[SkyLLH tutorial](https://icecube.github.io/skyllh/v26.1.0/html/tutorials/fitting_a_source.html).

In a 10–100 TeV true-energy check, ideal equal-area right-ascension averaging
at each declination removes 86.47% of the squared NFW profile norm after
effective area and livetime weighting. It removes 20.48% for the π⁰ model
and 5.59% and 5.42% for the KRA variants. An isotropic component is removed
to numerical precision. The projected KRA pair has cosine 0.999903.
These design diagnostics omit reconstructed observables and background
noise and have no detection calibration. [RA transfer results](../results/forecasts/dr2_ra_transfer.json).

### Fermi-LAT

Fermitools 2.5.1 reproduces all 370,000 bins of the two-year 3C 279 FSSC
reference counts cube exactly, including 207,751 selected counts and
the boundaries of all 37 energy bins within recorded precision. The published
source-map download contains counts and metadata without source
extensions, so the fit regenerates them with Fermitools. NEWMINUIT
converged with a negative log likelihood of 73,014.14241 and 207,406.9
predicted counts. Starting the eleven free spectral parameters at
alternating ±15% perturbations changed that objective by 0.00022 and
all eight anchor parameters by at most 0.21%. Three anchors missed the
chosen 3% tolerance relative to the downloadable fitted XML. The 3C 273
curvature differed by 8.46%, and the 3C 279 normalization and curvature
differed by 3.48% and 12.21%, respectively. The other five anchors were
within tolerance. The tutorial's printed results use a V3 isotropic
component and a different 3C 279 spectral family from the V2, log-parabola
configuration in the downloadable fitted XML. The benchmark comparison
therefore remains partial. The signed count, Pearson and deviance residuals
use the converged local benchmark prediction over 370,000 bins.
[Counts benchmark](../results/reproduction/fermi_counts_benchmark.json),
[likelihood comparison](../results/reproduction/fermi_fit_benchmark.json),
[signed residual FITS](../results/reproduction/fermi_3c279_residual.fits),
[NASA tutorial](https://fermi.gsfc.nasa.gov/ssc/data/analysis/scitools/binned_likelihood_tutorial.html).

Four August–September 2008 mission weeks pass the P8R3 SOURCE
selection, Front plus Back, quality filter and 90° zenith cut.
The inner-plane pilot has 2,279 events in 10–31.6 GeV and 413 events in
31.6–100 GeV. The counts and corresponding reconstructed-region
exposure products support a subsequent physically forward-folded
Galactic fit. [Count and exposure FITS](../results/archival/fermi_lat_observed_counts.fits),
[observed counts figure](../results/archival/fermi_lat_observed_counts.pdf).

### LHAASO

The fit reads official numerical tables with 10 inner and five outer
KM2A flux points from 2305.05372v2, and six inner and four outer WCDA
points from 2411.16021v2. The pipeline preserves asymmetric statistical
errors and uses their average for the symmetric Gaussian likelihood.
It estimates separate power-law indices in the two regions at the
collaboration's tabulated mean energies.

| Instrument | Inner index | Outer index | Range across tried systematic correlations, inner / outer |
|---|---:|---:|---|
| KM2A | 2.997 ± 0.055 | 2.987 ± 0.115 | 2.997–3.032 / 2.976–2.987 |
| WCDA | 2.712 ± 0.081 | 2.815 ± 0.266 | 2.693–2.712 / 2.815–2.822 |

The errors are local fit-curvature estimates for diagonal systematics.
The ranges vary the assumed pairwise correlation from zero to one.
This comparison corroborates the published direction of the inner-plane
spectral change. Different masks, the unknown cross-product covariance
and the partially overlapping telescope products preclude assigning
a new significance to that change here.
[KM2A results](../results/archival/lhaaso_km2a_spectrum.json),
[WCDA results](../results/archival/lhaaso_wcda_spectrum.json).

Projecting six public HERMES emission components through 259 published
WCDA exclusion circles retains 51.0% of the inner and 76.4% of the outer
region area. With independent systematic errors across bins, Base Min
requires an inner normalization of 1.246 ± 0.079 and Gamma-Optimized Min
requires 1.128 ± 0.072. Once these scales are fitted, their inner-region
χ² values are 2.013 and 2.006 for five nominal degrees of freedom. The
fitted χ² stays close under the other two covariance assumptions. These
summary spectra have limited discrimination between the two projected
Min baselines after freeing overall amplitude. The projection uses
equal solid angle and interpolation at the reported mean energies,
with no WCDA response weighting or independently recovered covariance.
[HERMES comparison](../results/archival/lhaaso_hermes_comparison.json),
[figure](../results/archival/lhaaso_hermes_comparison.pdf).

### HAWC, H.E.S.S., and gas

Downloaded and inspected an equatorial HEALPix 3HWC point-source
map, the ten overlapping-aperture HGPS maps and the HGPS source catalog.
These are archive-validation and source context products. The
matched-position graphs derived from HI4PI and Planck CO have 4,972
unmasked nodes and 37,806 possible edges. All five are connected with
weights chosen without consulting gamma-ray or neutrino counts.
[Tracer geometry](../results/archival/tracer_graph/tracer_graph_geometry.json).

The ten per-archive ledgers cover 86 downloads totaling 9.26 GB before
unpacking. Every cache file passed a fresh SHA-256 check against the
recorded digest. The literature extracts and code environments are
additional to that total. [Provenance summary](data_availability.md).

## Synthetic results

The main 25,000-realization test uses 1,500 training draws, 2,500 null
calibration draws and 3,000 test draws for each of seven scenarios.
The target scan-level false positive rate is 5%. Observed baseline rejection
rates are 4.63% for the angular graph, 5.47% for the physical graph scan,
and 5.00% for the matched-score scan. At an injection of 3.5% of expected baseline counts,
the physical graph scan rejected 4.83% of transport realizations
(95% Wilson [4.12%, 5.66%]), versus 75.4% ([73.83%, 76.91%])
for the matched-score scan. The same matched scan rejected 76.47%
([74.92%, 77.95%]) under a foreground error constructed to have exactly
the same detector mean as the transport alternative. This equality is an
identifiability result of the construction. The numerical fractions are
pilot estimates under the documented simulation.
[Graph results](../results/synthetic/graph_pilot.json),
[method and derivation](graph_calibration.md).

A second campaign covers six combinations of signal fraction
(1.5%, 3.5%, 10%) and angular kernel width (2.1° and 4.2°).
The simulations preserve the same graph definitions and observation
model, with 93,600 new independent draws. At 10% injection the
physical graphs reject 55.8% of the 2.1° compact-source realizations and
6.8% of their 4.2° counterparts. The observed response dependence is
consistent with the statistic losing fine structure during smearing.
[Sweep results](../results/synthetic/graph_sweep.json),
[sweep figure](../results/synthetic/graph_sweep.pdf).

## Acceptance gates

| Gate | Status | Required evidence still open |
|---|---|---|
| A, data integrity | Passed for used public inputs | Full production sky products, complementary extragalactic and foreground inputs, and complete ancillary responses. |
| B, benchmarks | Cascade fits, DR2 point source, and LAT counts cube passed | LAT fit converged with the archived configuration. Three spectral anchors differ from the downloadable fit beyond the chosen tolerance. |
| C, instrument validity | Passed for fixed cascade slices, DR2 point-source tutorial, and LAT counts/exposure | Validated arbitrary DR2 template likelihood and full LAT Galactic science model. Public LHAASO/HGPS/HAWC remain summary products. |
| D, physical models | Prompt spherical profiles and released model components are available | Independent propagation ensembles, gas/IC alternatives, source-population and secondary photon modeling. |
| E, numerical validity | Six prototype regression tests and response checks passed | Production convergence, gridding, advection/transport, point-source leakage and detector integration tests. |
| F, statistical calibration | Independent synthetic null and power pilot passed its limited checks | Coverage of intervals, realistic joint trials and foreground/signal mixtures. |
| G, observational robustness | Open | Valid Galactic residual forecasts and fits across foreground ensembles, masks, resolutions and independent regions. |
| H, novelty | Open | The proposed physical graph combination is distinct from the closest reviewed implementations, with no demonstrated performance gain yet. |
| I, reproducibility | A clean Linux checkout reran the cascade, spectral and graph pilot stages | External independent replication and an end-to-end production workflow. |
| J, claim integrity | Pilot claims linked to underlying evidence | Manuscript-wide assessment once the scientific scope and primary result are established. |

The project can currently support a scoped methodology and public-data
validation report. MNRAS source and submission PDF remain gated on an
observational result or a fully validated comparative limitation study.
The most consequential dependencies are an end-to-end diffuse response
and astronomical foreground ensemble for the LAT, paired calibration
trials for any cascade mixture inference, and validated processing of
the DR2 joint smearing response for extended templates.

The Windows Python 3.12 checks passed all six tests. A clean Linux checkout
ran all six requested Snakemake workflow steps. Its cascade, KM2A, WCDA,
and graph JSON outputs agree with the Windows runs within a relative
tolerance of 1e-5 or an absolute tolerance of 1e-11, with categorical and
integer fields equal. Values with Monte Carlo interpretation use the
uncertainties in their corresponding result tables.
