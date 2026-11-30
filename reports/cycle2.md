# Cycle 2 research record

## Archival photon observations

The analysis uses actual Pass 8 Fermi LAT SOURCE FRONT+BACK events. It applies
a 90-degree zenith limit, a 105-degree extraction cone around the Galactic
centre, and positive data-quality and nominal-configuration filters. The
fitted grid covers Galactic longitude ±90 degrees and latitude ±12 degrees in
one-degree CAR pixels. Sixteen logarithmic bins span 3.16–316 GeV. The count
response uses Fermitools 2.5.1, P8R3_SOURCE_V3, the computed exposure, PSF
convolution and two additional energy nodes on each side for dispersion.
The V3 empirical isotropic table has energy dispersion disabled.

The four-week software test has 16,613 photons and recovers the 2,692
previously reported 10–100 GeV photons exactly. Its fit used 2.02 million
seconds of filtered good time. The 52-week analysis covers 7 August 2008 to
6 August 2009. It uses 199,940 photons and 26,016,584 seconds of selected
good time. The two-year acquisition and all supported fitted periods are
identified in the manifests and result folders.

The fitted templates include separate HERMES H I and H₂ hadronic predictions,
inverse Compton, bremsstrahlung, source-group templates from the 4FGL-DR4
v32 XML and its 14-year extended template archive, and the empirical
isotropic component. A predeclared geometric bipolar template absorbs some
large-scale foreground uncertainty. Its fitted amplitude has no direct
Fermi-bubbles interpretation. The native individual-source extended fold
is used in the atlas. The independent aggregate shortcut missed 32% of
extended counts and was retained solely as a software-control diagnostic.
Typical epoch-specific catalog spectral changes remain a systematic.

For the 52-week fit, the Base Min and Gamma-Optimized Min deviances are
57,583.10 and 57,012.59. Both models fit the same bins with a nonnegative
scale for every component. The 570.51 difference describes the tested
foreground families. Their hypotheses are nonnested and precision is limited
by current astrophysical systematics. Several scales differ materially
from unity, and bremsstrahlung is at the zero boundary. The conditional
covariance refers to active fit parameters only. The atlas contains measured
counts, component and total predicted counts, signed counts, Pearson and
deviance residuals, exposure, the source sensitivity mask, and the covariance.

Files are under [LAT results](../results/cycle2/lat52/).
The instrument response is described in
[NASA's energy-dispersion documentation](https://fermi.gsfc.nasa.gov/ssc/data/analysis/documentation/Pass8_edisp_usage.html)
and the templates in the [HERMES release](https://zenodo.org/records/12802088).

Across weeks 010–113 the selection retains 390,096 photons and
52,495,087 seconds of LAT good time, spanning 7 August 2008 to
5 August 2010. The two released-template deviances are 69,004.82
for Base Min and 67,966.23 for Gamma-Optimized Min. The same sample,
response and source groups give deviances of 72,697.07 and 75,515.88
for the two original HERMES models. Replacing the constant CO-to-H₂
conversion with the published radial profile improves the original
deviances to 69,744.77 and 72,314.85. The published-template ordering
therefore reverses within the regenerated models and remains reversed
with the radial CO profile. Electron spectra and spatial resolution
also differ across these families, so these comparisons cannot isolate
the effect of radial diffusion. [Released-template atlas](../results/cycle2/lat104/) ·
[Original-template atlas](../results/cycle2/lat104_original/) ·
[Radial CO conversion](../results/cycle2/lat104_xco/).

## Detector benchmark

The historical FSSC counts match is preserved. Under the installed build,
the archived class and type cuts resolve via CALDB to SOURCE V3.
The sampled SOURCE V2/V3 area, PSF containment and energy-dispersion
densities were identical at all tested nodes for FRONT and BACK. The
distributed isotropic tables have identical SHA-256. Substituting the
V3 table and tightening NEWMINUIT's tolerance to 1e-5 gave identical
anchors in the controlled refits. The tutorial screenshot's different 3C 279
spectral family and original unmapped response provenance still prevent
calling this an exact historical spectral reproduction.

The modern V3 isotropic replacement passed prespecified total, bin and
pixel error bounds. Its total count mismatch was 0.90%, maximum over the
16 energy bins was 2.16%, and median pixel discrepancy was 1.05%. The
analytical single-amplitude maximum and likelihood difference matched
the independent Poisson objective to floating precision. A 24×24-degree
tile at longitude +60 degrees reproduced wide-cube observed counts in
every cell. The structured H I folded prediction agreed to 0.077% in
summed absolute voxel error over its trimmed interior. This is a limited
spatial response test. The additional extended-source tile calculation
uses the rejected aggregate approximation at a site with about 0.014
expected extended counts and serves as an approximation check.

[All response checks](../results/cycle2/validation/).

## Observed residual graphs and held-out experiments

Graph Method V1 remains fixed at the Cycle 1 commit. The new graph grid
has 4,320 nodes and 24,902 candidate edges. Nineteen sparse operators
include atomic, molecular, dust, alternate CO conversion, three halo
profiles, catalog-source density, and eight longitude-shift controls.
The shifts preserve tracer spatial ordering and latitude; their angular
weight bins and degree totals are balanced to the physical gas graph.
Effective edge counts are reported for each control. The first graph
eigenmodes use a sparse Lanczos eigensolver.

The one-year observed gas-graph roughness exceeds the fitted Poisson
reference under both diffuse models and both source-selection settings.
For the lowest energy band the unmasked excess is about 14 simulated
standard deviations. Its four-band Monte Carlo tail probability reaches
the resolution floor, 1/481. This demonstrates a structured
lack of fit under the stated baseline and approximate refit calibration.
The longitude controls and ordinary graph comparisons measure whether
the structure is specific to the unshifted gas graph. The joint gas graph
ranks sixth or seventh among itself and eight matched longitude shifts.
The observed roughness therefore shows poor fit without pointing to the
particular gas alignment.

The simulation uses four LAT energy bands, physically folded foreground
components, real gas and catalog geometry, and independent cohorts of
stochastic sources and foregrounds. Each sky is sampled in two Poisson
splits. The seven classes at 160 development, 200 validation and 480
held-out skies each yield 5,880 distinct realizations. The exact-template
oracle is shown separately. The ordinary template bank uses a fixed
independent set of alternate shapes. Baseline exceedance targets were
selected on validation skies and evaluated on the final cohort.

At the 5% false-positive target the graph-regularized bank detected
90.21% of transport realizations and the ordinary bank detected 89.79%.
Their paired difference is 0.42 percentage points, with a 95% paired
interval of −0.16 to +0.99 percentage points. The multiscale
energy statistic rejects 83.96% of transport and 85.21% of foreground
alternatives. The held-out combined classifier has 55.80% balanced
accuracy, alongside 47.17% for conventional features and 52.29% for
graph-only features. Only about 16% of transport is correctly assigned
by the combined classifier. Conditional accuracies and inconclusive
assignments are separate outcomes. The graph methods detect several
forms of mismatch without reliably separating transport from foreground
uncertainty. The signal response perturbations use approximations.
Absolute detection sensitivity of a specific observatory is outside
this experiment.

A second simulation replaces the gas-associated LAT count predictions
with four independently propagated, radiated and folded alternatives.
The training bank uses a lower conventional halo height and a radial
model with lower diffusion normalization. The held-out configurations
change the conventional source distribution to Lorimer and steepen the
radial diffusion gradient. With 480 Poisson realizations per held-out
case, the matched and gas-graph banks both detect 88.3% of the Lorimer
alternative and 100% of the steeper gradient, with respective null rates
of 4.6% and 5.2%. Only 20.0% and 19.6% of Lorimer replicates are assigned
to the correct class by the two banks. The result tests these model
configurations and nuisance draws. [Response-folded challenge](../results/cycle2/transport_graph/).

For the two-year released-template maps, the lowest-band unmasked
gas-graph roughness lies roughly 29–31 simulated standard deviations
above the fitted Poisson reference. The rank against the eight matched
longitude shifts ranges from fifth to ninth over both released families
and source selections. All four spectra reach the finite Monte Carlo
tail floor of 1/481. [Two-year graph calibration](../results/cycle2/lat104/observed_graphs.json).

[Observed results](../results/cycle2/lat52/observed_graphs.json),
[held-out tests](../results/cycle2/simulations/graph_cycle2.json),
[graph topology and controls](../results/cycle2/graphs/graph_geometry.json).

## Mathematical results and neutrino interpretation

For a symmetric graph matrix L and a Gaussian residual vector with mean
m and covariance C, expansion gives the trace plus quadratic mean
term tr(LC) + mᵀLm. The centred linear term and quadratic term have zero
covariance by vanishing third centred moments. Wick contractions give
the quadratic variance 2 tr(LCLC) and the linear variance 4 mᵀLCLm.
A coherent shift of size a changes the roughness mean at order a²,
whereas a fixed correctly oriented linear score responds at order a.
Instrument smoothing and profiling can reduce either response.
The Gaussian identities are tested separately from low-count Monte Carlo.

For independent splits and fixed nuisance estimates the cross-graph
noise expectation vanishes. Their independent noise contributes
tr(LC₂LC₁) to the variance. Shared astrophysical inputs and reused
fit parameters can correlate splits. The simulations preserve shared
sky realizations in both observations. The operator P = I − XX⁺ is
applied via an orthonormal basis of the whitened nuisance span, so
the effective information is the squared length of the projected
derivative. Poisson detector means that are equal component by
component have exactly zero KL divergence and the same distribution
under every common diagnostic.

For IceTracks-DR2, the public joint smearing cells are sampled jointly
conditional on true energy and declination, and folded with effective
areas and all 14 measured livetimes. Reconstructed groups preserve energy,
declination and estimated angular uncertainty. Conditional scores profile
out any RA-constant rate within a group. Projected cosine for the KRA
pair is 0.99928. The retained information fraction for reconstructed NFW
is approximately 12.9%, compared with 71.8% for π⁰ and 89.6–90.0% for KRA.
These are binned local conditional design metrics. The narrow 0.08-degree
Gaussian differs from the point check by 0.013 in L1, and the 3-degree
shape differs by about 0.93. Calibration uses independent uniform-RA
draws or conditional injected groups, with finite response sampling,
clipped large injections and no absolute diffuse normalization claimed.
The public NGC 1068 tutorial remains the independent point benchmark.

The original HERMES neutrino shapes were additionally folded through
the same public track response and tested against 1,643,355 events.
Within 10–100 TeV true energy, the conventional and radial shapes
retain 80.2% and 91.7% of the local information after conditioning on
right ascension. Their reconstructed projected cosine is 0.93268,
compared with 0.99928 for the public KRA pair. The original models
therefore have more distinct conditional shapes than the public KRA
pair. Their observed scores are small in this binned test and depend
on fixed shape and detector-weighting assumptions. [Original track templates](../results/cycle2/neutrinos/physical_template_response.json).

The LAT/WCDA photon-only comparison tries to share a single hadronic
multiplier within each HERMES transport prescription. The 52-week LAT
profile favours factors of 0.738 and 0.644 and WCDA inner-plane measurements
favour 1.287 and 1.166, respectively. Tying these factors gives conditional
profile penalties of 24.31 and 26.73 with the tested WCDA covariance.
This mismatch depends on the assumed energy extrapolation, mask,
response weighting and foreground nuisance span. Separate neutrino
response and consistency results are kept separate from the joint
photon fit. Overlapping IceCube releases do not enter any product
likelihood.

For the original conventional and radial models, tying the two photon
normalizations costs 25.58 and 80.46 in the scenario profile. The
published radial CO conversion gives tied costs of 34.81 and 84.87.
These profiles use geometric WCDA masks and bins above 1 TeV. The track
comparison independently gives an expected local distance of 0.76
standard-deviation units at an assumed 250 equal added events, using
the default CO neutrino maps. No calibrated mapping from a photon
multiplier to an absolute track count is available in this analysis.
[Original shared photon profile](../results/cycle2/cross_instrument/original/) ·
[Radial CO photon profile](../results/cycle2/cross_instrument/original_xco/).

[Track response results](../results/cycle2/neutrinos/),
[photon profile and neutrino forecast](../results/cycle2/cross_instrument/).

## Propagation and emission

The pinned DRAGON2 and HERMES C++ builds ran on native WSL Linux storage.
HERMES Python bindings drove the radiative calculations. The upstream
HERMES snapshot passed all 32 tests before the local reader
correction. The uncorrected cylindrical DRAGON2 reader differed from an
independent FITS-coordinate interpolation by 33.6% at the median and
154% at the largest of 72 positive proton checks. The radial grid starts
at the FITS radius minimum, and the HERMES interpolation interface stores
cell centres one half step inside the supplied origin. Correcting those
two axes reduced the maximum relative difference to 9.18×10⁻⁸ for both
an executed grid and a separate released grid. The old numerical
Dragon2D test anchor changes under the correction and is recorded.
The checked conversion is the HERMES flux-equivalent relation
\(n_J=4\pi J_{\rm GeV}/(c\,{\rm GeV[J]})\). It applies the
relativistic velocity convention, so a subrelativistic phase-space density
requires separate treatment. [Pinned source and input checksums](../data/manifests/cycle2-propagation-inputs.json).

Two released-input-scale runs and 24 reduced-grid variants finished.
The suite varies propagation radius, resolution, time stepping, diffusion
normalization, halo height, source profile, electron injection and radial
diffusion index. Halo-height variants change the diffusion normalization
with halo size as a simple grammage-motivated constraint. It is a sensitivity
suite, with individual comparisons to AMS and Voyager, rather than a
posterior sample. The reproduced conventional run uses the public input
and source table after isolating the active XML blocks. The radial run
uses the published radial diffusion parameters with the released
conventional injection table. Its original matching radial input was
absent from the archive. [Transport and reference model](https://doi.org/10.1051/0004-6361/202243714) ·
[Release files](https://zenodo.org/records/12802088).

The 26-model map ensemble covers the atomic and molecular hadronic
photon and neutrino channels at five sampled energies. The two anchor
models also have the six separated 1–1000 GeV gamma components used in
the LAT fit and matched absorbed gamma and neutrino products through
300 TeV. The coarse all-configuration grid offers a transport sensitivity
survey. It is too coarse for source masking or pixel-scale LAT inference.

The conventional regenerated proton and helium local spectra differ from
the released density grids by median absolute fractions of 0.13% and
0.17% over 5 GeV–100 TeV per nucleon. They differ from the high-rigidity
AMS data by median absolute fractions of 0.70% and 1.14%. The Voyager
bins that lie inside the propagation energy range number three for
protons and five for helium. Their median predicted-to-observed ratios
are 0.745 and 1.121. The radial run differs from the released radial
proton and helium grids by 33.2% and 39.9% at the median and exhibits much
larger discrepancies in positrons. These comparisons establish the
conventional nuclear benchmark and qualify the radial calculation as a
published-parameter variant. [AMS proton](https://www.ams02.space/publications/201501/) ·
[AMS helium](https://www.ams02.space/publications/201502/) ·
[Voyager data](https://doi.org/10.3847/0004-637X/831/1/18).

Against the selected AMS lepton and boron-to-carbon bins, the conventional
run has median absolute discrepancies of 15.1% for electrons, 82.6% for
positrons and 2.6% for B/C. The corresponding radial values are 15.4%,
89.8% and 23.0%. The positron deficits preclude using these configurations
as calibrated local positron models. The nuclear agreement alone cannot
establish the physical calibration of inverse Compton and bremsstrahlung.
[AMS leptons](https://ams02.space/publications/202102/) ·
[AMS B/C](https://www.ams02.space/publications/201602/).

The high-energy gamma-ray and neutrino predictions reuse the same propagated
proton and helium fields, H I and H₂ rings and AAfrag interaction family.
The high-energy photons include the HERMES absorption integrator. The
neutrino FITS products retain the interaction table's production convention.
The shape-only track response cancels an assumed constant flavor multiplier.
An energy-dependent flavor prediction and transferred cascade power are
outside these products. The observer is at 8.3 kpc, the intensity files
use Galactic HEALPix RING coordinates, and each energy layer carries
the physical differential units. [HERMES integrators](https://hermes-skymaps.github.io/hermes-docs/components/integrators/).

Across the LAT analysis region, increasing the native line-of-sight and
cache sampling at fixed NSIDE 32 changes total H I and H₂ intensities
by about 2.1% and 0.7% at 10–100 GeV. Comparing those maps with the
NSIDE 64 sampling reveals a larger molecular angular sensitivity. The
NSIDE 64 H₂ integrals are about 9% lower and their common-grid unit-integral
shape distances are about 0.59. The H I shape distance is about 0.15.
These explicit sky-sampling checks limit small-scale interpretation.
[Emission profiles and convergence](../results/cycle2/physical/emission_validation.json).

Radiating the released CR grids with the runtime's constant CO
conversion gives only 23% of the archived molecular gamma intensity
at 10 GeV in the LAT region. Applying the publication's radial
conversion to the same grids gives 94% for Base and 92% for
Gamma-Optimized. The remaining discrepancies include the angular
sampling and radiative recipe. In the separate original-model WCDA
projection, the published conversion moves the inner-plane required
hadronic multipliers from 3.52 and 5.52 to 1.56 and 2.50. These
values use equal-solid-angle masks and a scenario covariance. They
are spectral consistency checks without the collaboration's
exposure and migration weighting. [WCDA original models](../results/cycle2/cross_instrument/wcda_xco/) ·
[Published gas conversion](https://doi.org/10.1051/0004-6361/202243714).

At 300 TeV the HERMES absorption calculation reduces the tested
conventional gamma intensity by 4.6% over the whole sky and 7.2%
over the LAT analysis region. With the gas-target composition fixed,
proton-only projectiles give about 64–65% of the proton-plus-helium
gamma and neutrino intensities at 100–300 TeV. At 10 and 100 GeV,
substituting Kamae for AAfrag changes the tested total hadronic
gamma intensity by about 0.07% and 0.90%. These controlled results
apply to the selected grids and interaction implementations.
[Matched interaction checks](../results/cycle2/physical/emission_validation.json).

[Executed configurations, spectra, response checks, and FITS products](../results/cycle2/physical/).

## Acceptance status

| Gate | Supported result and remaining dependency |
|---|---|
| Reproducibility | Cycle 1 source and results preserved. Six Cycle 1 workflow rules, SHA-256 verification of 86 prior objects and 208 LAT weekly files, and 16 project regression tests rerun. The Cycle 2 workflow and native computational stages have separate cache and audit records. |
| LAT observations | Genuine signed count residuals pass coordinate, decomposition and likelihood checks for the tested fit. Full astrophysical attribution needs resolution and foreground convergence, variable sources and regional controls. |
| Likelihood benchmark | Modern component response passes. Exact historical blazar version remains open. |
| Graph calibration | Conservative evidence of foreground mismatch. Physical attribution and longer-range generalization remain open. |
| Propagation and radiation | Conventional local nuclear spectra and the corrected reader pass their stated benchmarks. The original radial spectrum, positrons and small-scale molecular morphology show sizeable differences. Physical variants are retained for sensitivity analysis. |
| Neutrinos | Validated public point-source reproduction and binned conditional response check. Absolute diffuse and a calibrated multimessenger likelihood remain open. |
| External photon surveys | WCDA published-mask spectral comparison and shared photon normalization sensitivity are available. Collaboration response, spatial profiles and covariance needed for KM2A, HAWC and H.E.S.S. joint fitting remain open. |
| Publication | MNRAS working source and draft use completed evidence with the remaining scientific gates explicitly recorded. |
