# Cycle 3 research record

## Observations and fit domains

The production count selection covers LAT weeks 010–271, from 7 August
2008 through 15 August 2013. It contains 946,703 photons in the
3.16–316 GeV bands and 132,385,578 seconds of good time. The early
two-year and late independent selections contain 390,096 and 556,607
photons. The archive uses the P305 and P310 weekly photon and spacecraft
members. It contains 524 input files totaling 50.66 GB. The 316 new files cover weeks 114–271. The response uses Fermitools
2.5.1, P8R3_SOURCE_V3, the matching 4FGL DR4 v32 source XML and
extended templates, and padded-bin energy dispersion for the physical
foregrounds. [FSSC archive](https://fermi.gsfc.nasa.gov/ssc/data/access/) ·
[New download checksums](../data/manifests/lat_weeks_114_269.json) ·
[Two final weeks](../data/manifests/lat_weeks_270_271.json).

Cycle 3 FITS atlases store the nominal design at unit amplitude and
write independently optimized full and source-retained products.
`FIT_KEEP` marks the likelihood training domain. `SOURCE_KEEP` keeps
the common selection available in both products. The full-region fit
restricted after optimization and the masked-region fit answer
different questions. In the two-year released conventional case,
the retained-region deviance decreases from 63,210.32 to 61,992.04
after refitting. The same masked fit performs markedly worse on
excluded sky. For every tested family the retained objective improves
under the separate likelihood fit. [Two-year atlases and fits](../results/cycle3/lat104/).

The early and late count cubes add exactly, voxel by voxel, to the
production cube. For the released pair the full-region
radial-minus-conventional deviances are −1,038.59, −1,566.42 and
−2,602.21 for the early, late and combined samples. The independent
source-retained contrasts are −707.99, −1,082.16 and −1,787.04.
All three longitude sectors favor the released radial member in
both epochs. The off-plane control changes from −3.03 early to
+11.66 late, while the Galactic Centre exclusion gives −1,681.14
and −2,332.98. The five-year released Base deviance on retained sky
moves from 80,832.61 to 77,979.80 with independent masking.
[Five-year atlas](../results/cycle3/lat262/) ·
[Independent late atlas](../results/cycle3/lat158_late/) ·
[Sector and epoch checks](../results/cycle3/regions/).

The four five-year SOURCE PSF quartiles contain 235,194, 247,667,
230,641 and 233,201 photons and reproduce the combined counts
exactly. Their summed exposure differs from FRONT+BACK by
0.00384% in relative L1. The matched CLEAN selection retains
923,768 photons, or 97.58% of SOURCE. These selection comparisons
measure counts and exposure. Transport fits used SOURCE FRONT+BACK.
Separate detector-response tiles at Galactic longitudes −60°, 0°
and +60° recover identical counts and coordinates. The largest
trimmed H I, H₂ or IC count-space discrepancy is 0.512%, within
the prespecified 1.5% tile tolerance.
[Event-selection sensitivity](../results/cycle3/selections/) ·
[Tiled response validation](../results/cycle3/response_tiles/tile_validation.json).

The source comparison ranks eight high-test-statistic 4FGL point
sources inside the Galactic field, forward-folds their individual
spectra, and removes their nominal contribution from the grouped
catalog prediction. Supported spectral families for the four
highest-ranked sources are bracketed by physical Fermitools folds.
This test retains the individually folded extended catalog templates.
The individual rate fits lower deviance by 497.43 early and
361.92 late. Bright-source neighborhoods account for 437.33 and
323.94 of those improvements. The spectral brackets give a further
5.20 and 0.83. The fitted intensity scale for 4FGL J1833.6−2103
changes from 0.376 to 0.872 relative to its long-duration catalog
spectrum. Those values are conditional on the tested foreground,
source grouping and spectral model.
[Early source fits](../results/cycle3/bright104/) ·
[Late source fits](../results/cycle3/bright158/).

## Attribution, calibration and convergence

The principal experiment holds radiation, detector kernel and native
hadronic resolution fixed and compares a crossed set of particle-grid
provenance, transport, CO conversion and lepton choices. Negative
deviance differences favor the radial member of the tested pair.
For released CR grids the full-domain differences range from −1,361
to −1,230. For the uncalibrated regenerated grids they range from
+1,898 to +3,346. Photons and their detector predictions come from
actual calculations, and the comparison uses the same 390,096
selected photons and source mask.

With a common lepton model, changing the CO profile shifts the
released-grid contrast by +85.6 deviance units and the regenerated-grid
contrast by −864.2, an interaction of −949.8. Profiling positive
mixtures of the two CO maps leaves differences of −1,275.21 for the
released grids and +2,014.53 for the uncalibrated regenerated grids.
With both regenerated H₂ maps at NSIDE 128 the comparison gives
+2,108.99, still favoring the conventional member. These statements
apply to the indicated physical and nuisance designs. The profiled local Fisher information retains 41.7–42.0% of the nominal released contrast and 6.0–12.1% of the nominal regenerated contrast after nuisance projection. [Factorial fits and singular values](../results/cycle3/attribution/foreground_attribution.json).

An independent two-stage DRAGON2 calibration constrains proton and
helium above 50 GV with every third bin held out. It revises source
indices and abundance and uses a bounded grammage-motivated diffusion
adjustment informed by B/C. The second actual rerun reaches median
absolute held-out proton and helium errors of 0.79% and 0.63% for the
conventional case, and 0.58% and 2.62% for the radial case. With common
leptons and the same CO and response implementation, the revised
models give a full-region radial-minus-conventional difference of
−137.29 and a masked difference of −217.65 at two years. The five-year
common-lepton contrasts are −231.85 and −441.70. The two-stage
calibration changes several physical parameters together. This
establishes local-calibration sensitivity, with individual physical
drivers yet to be isolated. The exact original radial input and
an adequate primary positron model remain scientifically relevant
missing ingredients. In the common-lepton, radial-CO study, the
calibration changes the observed two-year contrast by −2,035.
Across 160 paired realizations per reference world the 2.5th to
97.5th percentile shift is −1,011 to −800 under a released radial
count mean and −651 to −435 under a calibrated radial mean.
The different intervals are conditional sensitivity estimates.
[Refined CR comparisons](../results/cycle3/propagation_refined/calibrated_propagation.json) ·
[Five-year calibrated fits](../results/cycle3/lat262_calibrated/) ·
[Paired transport simulations](../results/cycle3/transport_uncertainty/).

The primary convergence design fixes the density, molecular conversion,
48 × 48 × 24 cache and 360 LOS steps. Under the same LAT response,
NSIDE 64 and 128 differ from 256 by 15.05% and 5.28% in folded relative
L1. The NSIDE 128 versus 256 comparison changes the fitted deviance
by 33.03 under the test design. In the extension, 256 versus 512 has
2.13% relative L1, just above the prespecified 2% count-shape
tolerance. All four broad-band totals agree within 0.25% in that
pair. The NSIDE 512-to-1024 comparison using bilinear centre samples
gives 2.004% in folded relative L1 and raises the full-fit deviance
by 115.84. Equal-area averaging over 8 × 8 subpixels per 0.25° CAR
pixel lowers that shape difference to 1.191%. All four band totals
then agree within 0.012%, while the 1024 full and masked deviance
differences are +66.32 and +60.80. At fixed NSIDE 1024, 4 × 4 versus
8 × 8 averaging
differs by 0.330% in count shape. Changing the NSIDE 1024 projection
from centre sampling to 8 × 8 lowers deviance by 84.31. The
area-averaged comparison passes the adopted count-shape tolerance
for this single conventional H₂ template. The original and calibrated
transport fits still use their documented foreground resolutions.
[Folded-count comparisons](../results/cycle3/attribution/) ·
[Latitude profiles and angular power](../results/cycle3/convergence/).

Earlier controlled radiation checks provide context for the factors
held fixed in Cycle 3. At fixed NSIDE 32, increasing native LOS and
cache sampling changes the regional H I and H₂ intensity totals by
2.1% and 0.7% at 10–100 GeV. A proton-only projectile calculation
gives 64–65% of the proton-plus-helium gamma-ray and neutrino intensity
at 100–300 TeV. At 10 and 100 GeV the Kamae versus AAfrag total
changes are 0.07% and 0.90%. The 300 TeV absorption reference changes
the conventional line-of-sight intensity by 7.2% over the LAT
analysis region. These are matched radiation checks for the tested
inputs. Their impact on the whole paired transport contrast,
independent gas-ring uncertainties, the ISRF, and source/lepton
calibration needs further modeling.
[Cycle 2 matched radiation checks](../results/cycle2/physical/emission_validation.json).

## HERMES interpolation and reproducibility

Four manufactured grids tested constant, linear and nonlinear
fields, central and edge cells, azimuth rotations, multiple spatial
resolutions and nonzero radial origin. Across 24,360 in-domain
point and energy queries for four species, the corrected maximum
relative difference is 9.18e−8. The origin-only correction still
returned flux below a nonzero minimum radius. The added radial
boundary guard gives the expected zero extension. HERMES exposes
an exact energy-node lookup in this reader. The off-node regression
documents that behavior.

The old default proton regression anchor was derived from the
displaced reader. Reading the two adjacent FITS data values and
interpolating at 8.3 kpc gives 2,115,811.564176493 m⁻³ J⁻¹, matching
the new numerical anchor. With that update and the domain guard,
the full upstream HERMES suite passes 32/32. The displaced source
initializer is also present in tag v1.1.0. The effect on each public
radiation release depends on its generation branch. The upstream
issue draft and standalone reproducer are available in this private
project. [Draft issue](hermes-upstream-draft.md) ·
[Manufactured grid and build results](../results/cycle3/hermes/).

## Graph inference and model holdout

The Cycle 2 graph calibration removed zero-amplitude columns by
forming the nuisance basis from fitted component maps. Cycle 3
uses the nominal derivatives and compares exact constrained Poisson
fits, unrestricted linear approximations and tangent-cone fits
on matched Poisson realizations. Results distinguish restricted
full fits, independent masked fits and masked-fit extrapolation.

Using separate 256 calibration and 1,024 evaluation draws per
released baseline, there are zero exceedances of the all-view
maximum over graphs and energies for either foreground. The
per-family empirical floor is 1/1,025, the one-sided upper 95%
tail-rate bound is 0.00292, and the two-family Bonferroni value
is 0.00195. These results concern conditional lack of fit with
the two fixed foreground families. The physical gas alignment
ranks eighth or ninth of nine for the retained sky and first
for the badly predicted excluded source region. Across 33 matched nonzero survey rotations
the true tracer alignment ranks 20th to 30th of 34 in the released
conventional case and 11th to 34th in the released radial case.
Independent
hadronic amplitudes in four bands reduce the high-energy
retained graph excesses to 0.45 and 0.75 descriptive null SDs.
[Refit and model-misspecification checks](../results/cycle3/graphs/) ·
[Rotation controls](../results/cycle3/rotations/).

Independent early–late residuals retain coherent structure after
separately fitting four-band gas amplitudes. For the lowest band,
the angular graph gives 31.9 and 34.8 descriptive reference SDs for
the two released baselines. The joint gas graph gives 24.0 and 24.3.
These measurements use 192 pairs of independent conditional reference
draws for each family. In the highest band the joint-gas cross-power
is weak and negative. Positive low-band cross-power reappears under
multiple graph choices and supports repeatable structured mismatch.
[Cross-epoch graph comparison](../results/cycle3/cross_epoch_graphs/).

With the frozen Cycle 2 physical simulations, the known-class
balanced accuracy gain from combined features is 8.63 percentage
points over conventional features. The paired 95% interval is
7.14 to 10.06 percentage points, conditional on the simulated
class distributions. The combined classifier still accepts 70.2%
of the unknown alternate-foreground case. The eight-model
holdout gives a −6.21 percentage point difference for the joint gas
graph against the conventional bank. The four-family resampling
interval is −17.81 to 0.00 points and the conditional fixed-model
interval is −7.03 to −5.39 points. The angular graph comparison
gives −2.77 points with four-family interval −9.73 to +1.41. [Paired classifier and selective curves](../results/cycle3/classification/) ·
[Forward-folded group holdout](../results/cycle3/model_holdout/).

## Conditional tracks and external photon measurements

The public IceTracks-DR2 calculation caches two independently
seeded integrations over the 14-season response, verifies Earth
track flux against the stated area units and conditions the observed
allocations in right ascension. The exact conditional mixture keeps
all probabilities nonnegative and removes the Cycle 2 injection
clipping. The radial-CO pair gives an Asimov distance of 0.92 at
250 equal unconditioned signal events and reaches three units at
about 912 events. Under a one-third Earth track-flavor scenario and
the previously fitted LAT photon normalization, the two track
expectations are about 59 and 17 events in 10–100 TeV. These are
conditional predictions whose interpretation depends on the table
flavor convention, the spectral extrapolation and the physically
incomplete foreground model. The independent response
integrations agree to 0.8–2.4% in total rate but differ by 0.166–0.215 in
normalized fine-cell L1 across the four original templates.
Independent coverage across four injected strengths is 86.4–92.0%
over 800 draws per validation cell. The conventional template at
50 injected events gives 86.4%, with Wilson 95% interval 83.8–88.6%,
so the nominal 90% calibration shows local undercoverage.
Both observed radial-CO conditional profiles peak at the tested
zero-event boundary. Transferring only the LAT profile cost range
ΔD ≤ 3.84 gives 57.76–59.97 and 16.42–17.14 expected events.
Profiling the alternate model strength gives conditional Asimov
distances of 0.123 and 0.053 at those LAT-derived strengths.
The IceCube cascade analysis remains
an independent release comparison in the repository.
[Exact conditional and physical sensitivity results](../results/cycle3/tracks/).

An HGPS-anchored unresolved population scenario models active SNR,
PeVatron, PWN and TeV-halo phases with distinct spectra, luminosities and
extents. Positive leptonic and hadronic components are averaged using
the WCDA geometric source mask. Across 180 draws the median fitted
inner-plane diffuse multiplier falls from 1.56 to 1.37 for conventional
and from 2.50 to 2.21 for radial transport. It remains above the
respective 0.76 and 0.48 LAT multipliers under these assumptions.
This is a WCDA effective-energy consistency test. Survey exposure,
migration, catalog selection functions and spectral covariance
remain outside the calculation.
[Population and WCDA results](../results/cycle3/populations/) ·
[HGPS population measurement](https://arxiv.org/abs/2006.04106) ·
[WCDA publication](https://doi.org/10.1103/PhysRevLett.134.081002).

A separate KM2A projection uses the 232 published resolved-source
circles and preserves 61.47% and 80.28% of the inner and outer
geometric regions. For the older regenerated models and a 0.5
systematic-correlation scenario, the supported effective-energy
bins give conventional multipliers of 1.64 and 2.04 and radial
multipliers of 3.64 and 6.73. Averaging geometrically over the
complete reconstructed bins gives 1.61 and 1.90 for conventional
and 3.55 and 6.12 for radial. These ratios use the archived
sub-300-TeV model support. Reconstructed bin edges supply one
weighting sensitivity, with the collaboration's migration and
covariance needed for an instrument likelihood. Published
latitude and longitude plots guide the interpretation, with no
binned profile covariance in the analyzed ancillary release.
[KM2A flux and mask comparison](../results/cycle3/km2a/) ·
[KM2A publication](https://doi.org/10.1103/PhysRevLett.131.151001).

The independently calibrated transport models were also propagated to
high-energy attenuated gamma rays and production neutrinos using the
same nuclear grids. The five-year LAT common hadronic amplitude is
0.848 for conventional and 0.569 for radial. WCDA inner-plane amplitudes
are 2.024 and 1.688 under equal-area and effective-energy weighting,
and KM2A inner-plane amplitudes are 2.144 and 1.643. Adding between
zero and twice the released Base lepton intensity changes the WCDA
amplitudes by at most 0.006 across these models and regions under the
0.5 correlation scenario. The separately tested stochastic population
scenario has a considerably larger effect. None of these scenarios
closes the LAT-to-TeV normalization gap.

Under the one-third Earth track fraction, the refined models give
49.41 and 39.90 expected tracks for the selected seasons. Propagating
the conditional five-year photon profile cost ΔD ≤ 3.84 gives
48.88–49.95 and 39.45–40.35 events. Optimizing the alternate track
normalization gives conditional Asimov distances of 0.089 and 0.104.
The small intervals reflect the fixed-model photon fit. The
GeV-to-PeV CR extrapolation and neutrino flavor convention are much
larger uncertainties. A flavor-resolved prediction needs separate
production and propagation inputs.
[Calibrated photon and track scenarios](../results/cycle3/calibrated_consistency/).

## Scientific acceptance gates

| Gate | Status |
|---|---|
| Preservation | All 305 Cycle 2 committed product checksums independently verified. |
| Masked likelihood | Separate source-retained and full-region fits with distinct training masks and nominal derivatives. |
| HERMES implementation | Full upstream suite and manufactured-grid regression pass in the corrected build. |
| Angular convergence | The conventional H₂ convergence test passes with equal-area CAR averaging. The broader foreground bank and its likelihood ordering still require a common fine-resolution validation. |
| Transport inference | The tested ordering depends on the measured local CR calibration and input-grid provenance. Independent attribution of Galactic transport remains open. |
| Graph inference | Lack of fit survives constrained refits. Known-class gains do not establish reliable unknown-class attribution. |
| Multimessenger connection | Conditional shape and count scenarios are available. Absolute joint inference still requires shared foreground and detector calibration. |
| Submission readiness | Working article. Requires foreground convergence, wider detector and selection robustness, verification of data availability and authorship, and a calibrated uncertainty model for the transport contrast. |
