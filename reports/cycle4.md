# Residual-sky tomography research record

The central result is a sensitivity of the apparent Galactic transport preference to the particle grids and the gas foreground. The same two-year LAT photons give opposing likelihood orderings with the released and independently regenerated grid pairs. Local nuclear recalibration weakens the regenerated comparison and changes its sign. Fitting independent atomic and molecular amplitudes in four energy bands reverses that recalibrated comparison again. These fits show which physical and nuisance assumptions govern a likelihood ordering.
[Controlled attribution figure and fit record](../results/cycle4/foreground_profiles/) · [Cycle 3 evidence](cycle3.md).

## Observations and controlled foregrounds

The five-year analysis uses 946,703 SOURCE photons at 3.16–316 GeV from weeks 10–271. It uses Fermitools 2.5.1, a one-degree Galactic count grid, catalog and diffuse templates folded with the matching P8R3 IRF, and a separate reduced likelihood on a common source mask. Eight bright point sources have individual fitted amplitudes. The supported catalog shapes also have two pre-folded nearby slopes. Island-like source exclusions, the Galactic Centre cut, three disjoint longitude sectors and an off-plane control have separately optimized count likelihoods.
[Observation selection](../results/cycle3/regions/) · [Production configuration](../configs/cycle4/production.json).

| Two-year model pair | Nominal full | Positive CO/IC alternatives | Four-band gas and alternatives | Nominal retained | Four-band gas and alternatives, retained |
|---|---:|---:|---:|---:|---:|
| Released | −1275.21 | −1276.24 | −874.21 | −1012.73 | −699.03 |
| Independently regenerated | +1897.82 | +2014.53 | +850.77 | +1483.11 | +620.76 |
| Locally recalibrated | −137.29 | −137.29 | +265.16 | −217.65 | +119.30 |

The values are radial-minus-conventional Poisson deviances. A constant-CO template on the recalibrated particle grids was unavailable for that mixture. The uncertainty exercise profiles physically tabulated count shapes and imposes positivity, with no fitted prior over these designs. Singular values of the whitened designs and the residual differential direction are recorded for each case.
[Observed Poisson profile record](../results/cycle4/foreground_profiles/observed_nuisance_profile.json).

The directly measured change associated with local nuclear recalibration is −2035.11 in the nominal two-year factorial design. Eight simulation worlds contain 96 independent exact constrained refits each. They use correlated gas morphology, radial-to-constant CO interpolation, alternate folded IC, a positive stochastic disc population, catalog-source perturbations and simple exposure/PSF perturbations. The observed calibration shift lies beyond every central 95 per cent scenario interval. The released combined interval is [−1910.0, +71.9], with a median of −916.2. Two of 96 draws reach a shift at least as negative as the observation, and 34 of 96 change the contrast sign. The calibrated combined world gives five sign changes out of 96. These are frequencies within specified generating scenarios.
[Simulated worlds and draws](../results/cycle4/discrepancy/).

## Angular convergence and observing robustness

The frozen component gate requires each detector-space relative L1 difference and reconstructed energy-band change to be at most 2 per cent. The pair contrast must retain its sign and move by at most 25 deviance units and 10 per cent of the final absolute contrast. The adaptive comparison changes H I from NSIDE 128 to 256 within ten degrees of the plane and H₂ from 512 to 1024 within eight degrees. The intermediate shoulders extend to 25 degrees and are shared. Both levels use the same NSIDE 64 exterior. The CAR projection uses an equal-area 8 by 8 quadrature at 0.25 degrees. Angular powers, absolute count differences, fit amplitudes and the likelihood contrasts are distinct diagnostics.
[Frozen configuration](../configs/cycle4/production.json) · [Radiation recipes](../results/cycle4/emission/) · [Reused molecular layers](../results/cycle4/foreground_reuse.json).

The complete bank contains 24 checked hadronic projection recipes, covering both components at both angular levels for each of the six physical grids. All 96 component comparisons across the eight individual LAT selections and epochs meet both count criteria. For five-year SOURCE, the prediction L1 differences are 0.894–1.194 per cent. Across all selections the maximum is 1.326 per cent. Of 54 full- and retained-domain likelihood comparisons, 43 meet the frozen contrast criterion. Including the separate regional controls, 85 of 99 pass.

| Five-year SOURCE pair | Full intermediate | Full finest | Full gate | Retained intermediate | Retained finest | Retained gate |
|---|---:|---:|---|---:|---:|---|
| Released | −3039.91 | −3054.61 | Pass | −2409.71 | −2429.38 | Pass |
| Independently regenerated | +4944.98 | +4972.99 | Absolute drift 28.01 exceeds 25 | +3676.59 | +3697.55 | Pass |
| Locally recalibrated | +27.30 | +8.95 | Relative drift 205 per cent exceeds 10 per cent | −387.37 | −410.79 | Pass |

The finest calibrated SOURCE comparison is +484.43 with the Galactic Centre excluded. It gives +667.33 west, −1566.18 at central longitudes, +1064.49 east and +13.11 off the plane. Finest early and late full-region contrasts remain opposite at −18.12 and +18.58. The finest full PSF quartile contrasts are −74.03, −25.69, +75.40 and +25.67. Their joint comparison gives +29.39 full and −344.25 retained. CLEAN gives +123.64 full and −293.61 retained. The weak calibrated full-region contrast fails in the joint quartiles and CLEAN. Finest conventional epoch transfer costs 78.10 deviance units early to late and 54.91 late to early. The radial costs are 97.94 and 69.18.

The quartiles partition the 946,703 SOURCE photons exactly, and CLEAN retains 923,768. Independently refolding the shared SOURCE IC, bremsstrahlung and catalog extended shapes reproduces the archived arrays. The sums of the four PSF-specific folded IC, bremsstrahlung and extended count arrays differ from FRONT+BACK by 0.060, 1.202 and 2.120 per cent in relative L1. The independently folded points differ by 1.079 per cent. The fold tool recovered the final large CLEAN catalog batch from its original Fermitools source map partitions and reproduced a completed reference batch voxel by voxel.
[Production likelihoods and convergence](../results/cycle4/production/production_likelihood.json) · [Shared response check](../results/cycle4/shared_response/) · [CLEAN fold verification](../results/cycle4/observations/clean_joined_source_maps.json).

The independently folded NSIDE 64 control gives −231.96 and −519.96 for the five-year full and source-retained contrasts. The Galactic Centre cut gives +169.25, and the west, central longitude and east sectors give +569.43, −1725.60 and +929.41. The off-plane contrast is +21.89. The full early and late contrasts are −137.31 and −104.04. The full-region penalty for transferring conventional amplitudes is 76.29 early-to-late and 53.65 late-to-early. The radial penalties are 98.45 and 69.54. Both transfers profile the named sources and isotropic amplitude in the target on its independent response.
[Independent response and epoch control](../results/cycle4/source_epoch_control/production_likelihood.json).

Independent quartile fits at the control resolution give full-region contrasts of −186.20, −88.13, +36.60 and −15.05 from PSF0 through PSF3. The joint fit of all four with shared physical and source parameters gives −217.29, or −451.30 in the retained region. PSF2 also changes sign between the full and retained likelihoods. With SOURCE at level 64, regrouping the point sources gives −231.86. Fitting individual nominal spectra gives −231.50 and allowing the spectral brackets gives −231.96. The spectrum and source treatment has a small effect on this global contrast for the tested bright-source design.
[PSF partitions, joint fit and spectral treatment](../results/cycle4/psf_resolution_control/production_likelihood.json).

At the first adaptive level, the five-year full-region calibrated contrast becomes +27.30, compared with −231.96 at NSIDE 64. The retained contrast remains negative at −387.37. The early and late full-region fits give −12.24 and +30.72. The three SOURCE source choices at this level give +36.88 with the grouped catalog, +27.92 with individually fitted nominal spectra, and +27.30 with the spectral brackets. The comparison shows sensitivity to angular integration as well as to the physical foreground.
[Intermediate adaptive SOURCE and epoch likelihoods](../results/cycle4/source_intermediate_calibrated/production_likelihood.json).

## Physical nuclear calibration and high-energy emission

The preserved Cycle 3 calibration uses AMS-02 proton, helium and B/C information, with a separate Voyager comparison. The new high-energy check uses released DAMPE proton and helium, CALET, CREAM-III and LHAASO proton and helium measurements. CREAM helium energies and differential intensities are converted from per nucleon to per nucleus. The measured proton and helium fluxes near the knee are compared separately. The original proton median absolute errors are 73.9 and 74.6 per cent over supported LHAASO knee measurements.

Six DRAGON2 runs vary the softening scale for both transport prescriptions, train on two-thirds of the high-energy DAMPE bins and reserve every third ordered bin and all other measurements. The held-out proton median absolute discrepancies fall from 15.6 and 17.0 per cent to 4.8–6.3 per cent across the new grids, with four held-out points per case. Helium remains near or below 2.9 per cent in five held-out bins. The proton knee discrepancies remain 72.7–75.1 per cent and the helium knee differences span 19.0–20.4 per cent. External CALET proton comparisons are close to 6 per cent, while CREAM proton performance degrades in the refitted examples. The original local positron discrepancy of approximately 83 per cent remains. The six models test selected high-energy injection choices with fixed transport laws. They sample neither an inferred propagation posterior nor the full knee model space.
[Nuclear data and checksums](../results/cycle4/nuclei/nuclear_validation.json) · [Six propagated models and held-out data](../results/cycle4/nuclei/nuclear_ensemble.json) · [High-energy radiation recipes](../results/cycle4/high_emission/).

The local all-nuclei spectra also miss the independent LHAASO all-particle knee shape. Normalizing each curve at 1 PeV and using the same log-energy intervals, the published fitted shape steepens from −2.74 over 0.5–2 PeV to −3.10 over 5–10 PeV. The propagated models instead harden. The six injection scenarios predict a 28.7–31.0 per cent increase in mean logarithmic nuclear mass from 0.3 to 3 PeV where the published measurement reports an approximately 24 per cent decline. This comparison uses the published all-particle fitted shape and quoted composition trend.
[Shape reproduction and comparison](../results/cycle4/nuclei/nuclear_knee_shape.json) · [LHAASO all-particle and composition measurement](https://doi.org/10.1103/PhysRevLett.132.131002).

## Graph identifiability

The earlier known-class comparison gains 8.63 percentage points in balanced accuracy from combining graph and conventional template features, with a paired 95 per cent interval of 7.14–10.06 points. The earlier physical group holdout gave a −6.21 point difference for the joint gas graph relative to conventional features. Cycle 4 keeps the regenerated and recalibrated models in one provenance group. It compares ten physical cases in four complete model-level folds, with centroids and nuisance-projected feature geometry, matched angular smoothing and graph regularization strength checks.
[Known-class results](../results/cycle3/classification/) · [Earlier physical holdout](../results/cycle3/model_holdout/) · [Broader holdout and unknown foreground](../results/cycle4/graph_holdout/).

The joint gas graph and ordinary matched features classify every sample in the released and regenerated holdouts as conventional and return 50 per cent balanced accuracy on both. Unit-direction features recover 99.1 per cent balanced accuracy on released grids, while the regenerated group remains at 50 per cent. For the gas graph, class centroid separation is only 0.35–0.42 times the mean training model distance to its own class centre. Changing regularization strength preserves the same two collapses. The nested provenance-group radius accepts every realization of the tested alternate sky. A tighter training-family radius rejects all 160 alternate draws in each fold and retains 47.2–97.2 per cent of known observations across the four gas-graph folds. Selective accuracy among those retained spans 55.2–100 per cent. This alternate sky is one family of foreground error and the repeated-count intervals keep the physical models fixed.
[Held-out geometry, accuracy, abstention and repeat-count intervals](../results/cycle4/graph_holdout/holdout_geometry.json).

The noise-suppressed cross-epoch graph statistic is sensitive to coherent Galactic residual structure. The earlier empirical reference used independently simulated calibration and evaluation skies. Coherence can reflect any physical or instrumental error shared across epochs. Descriptive reference standard deviations retain their simulated-distribution meaning.
At the finest resolution the conventional and radial gas-graph cross-powers in 3.16–10 GeV are 0.344 and 0.347. The angular graph gives 0.448 and 0.449. Agreement between the controls and transport pairs supports repeatable residual structure and leaves its cause unresolved.
[Fine independent-epoch graph evidence](../results/cycle4/fine_cross_epoch/) · [Earlier independent-epoch graph evidence](../results/cycle3/cross_epoch_graphs/).

## Matched GeV and TeV comparisons

The newly binned all-longitude LAT archive gives 653,346 photons in the 70 degree tile and 343,217 in the 180 degree tile before the matching cuts. The two tiles overlap outside the final analysis windows. The inner and outer comparisons use the published 15–125 and 125–235 degree longitude cuts and the absolute five-degree latitude cut. Each nominal pixel retains at least 80 per cent of its solid angle after the WCDA or KM2A source exclusions. In the older-angular LAT control the inner WCDA geometry retains 94,147 events. Its conventional and radial LAT multipliers are 0.186 and 0.166. WCDA gives 2.024 and 1.688 with the same sectors and published mask geometry, using half-correlated spectral systematics. The outer calibrated radial fit reaches the zero hadronic boundary under both masks. Such values describe the particular LAT gas, lepton and source decomposition.
[LAT tile receipts](../results/cycle4/observations/) · [GeV–TeV normalization and spectral tests](../results/cycle4/matched_resolution_control/).

The intermediate angular bank gives 0.252 and 0.225 in the inner WCDA geometry and 0.328 and 0.306 in the outer WCDA geometry. Its outer KM2A multipliers are 0.336 and 0.315, compared with 2.405 and 2.736 from KM2A. The intermediate and older fits therefore differ in the inferred GeV hadronic contribution while retaining a gap in every tested comparison.
[Intermediate matched spectra and likelihoods](../results/cycle4/matched_intermediate_calibrated/).

At the finest level the corresponding inner WCDA LAT multipliers are 0.252 and 0.224, compared with 2.024 and 1.688 in WCDA. The outer KM2A values are 0.338 and 0.317 in LAT versus 2.405 and 2.736 in KM2A. The gap persists with genuinely matched geography and remains sensitive to survey-specific source and foreground treatment.
[Fine matched spectra and likelihoods](../results/cycle4/matched/).

The six independent high-energy injection scenarios move the TeV profiles materially. Their inner WCDA hadronic multipliers span 1.38–1.43 and 1.02–1.05 for the conventional and radial families. The outer KM2A values span 2.21–2.30 and 2.34–2.44. The comparisons vary the WCDA lepton shape amplitude, the correlation of published systematic errors and the KM2A top-hat weighting over reconstructed energies. They preserve the p/He composition and use AAfrag with photon attenuation throughout. The earlier unresolved-source population exercise is archived and supplies an additional explicit scenario. The public survey products cannot identify common unresolved-source samples or recover complete cross-survey covariances.
[Nuclear and energy-weighting scenarios](../results/cycle4/tev_ensemble/) · [Unresolved-population exercise](../results/cycle3/populations/).

## IceTracks coverage and physical transfer

The observations include 1,643,355 public tracks. Two previous independent response integrations have normalized shape L1 differences of 20.06 and 21.49 per cent on the original fine reconstruction grid. Pooling at fixed seasons, 12 sine-declination groups, 3 reconstructed-energy groups, and 24 right-ascension cells gives 6.29 and 7.55 per cent. For the pooled conditional shape test, a 250-event scenario gives an Asimov distance of 0.422 and approximately 1870 events give three units. Both observed conditional profiles peak at zero on the tested grid.

Separate 1,500-draw calibration and validation experiments cover nine strength points from zero through 2500 tracks and four background scenarios. The latter vary the group total plug-in and add a 0.3 per cent RA harmonic at two phases. Minimum measured 90 per cent cutoff coverages are 89.87 and 90.07 per cent over the two model families and the tested grid. The reported conditional forecasts use the specified responses and background assumptions.
[Coverage, observed profiles and pooling checks](../results/cycle4/tracks/conditional_validation.json).

Across four p/He channels, the legacy HERMES table divided by the sum of explicit electron and muon charges has median ratios of 1.023–1.027 in the comparison. A separate AAfrag calculation applies averaged oscillations before sky integration and yields a median Earth muon-flavor fraction near 0.361 across the tested channels. The public response combines the two charges. Using independent stratified samples for true energies 1–10, 10–100 and 100–1000 TeV, the previous tied LAT normalizations predict 209.32 conventional and 158.71 radial tracks. Their independent integration rate differences are 0.34 and 1.10 per cent and normalized shapes differ by 4.86 and 5.81 per cent. Profiling the alternate family strength gives Asimov separations of about 0.11–0.13 across the two scenarios and integrations. The photon transfer conditions on the cosmic-ray extrapolation, latent photon scaling and public effective area.
[Physical ensemble](../results/cycle4/tracks/track_photon_scenarios.json) predicts 265.8–276.0 conventional and 223.2–232.0 radial tracks under three high-energy injection scenarios per family. The conditional alternative-family separations at those rates are 0.21–0.24.
[Flavor check and response products](../results/cycle4/tracks/) · [Published IceTracks release](https://doi.org/10.7910/DVN/MMIIZA).

## Publication and verification

The MNRAS paper centers on controlled foreground dependence and uses the track and spectral comparisons to delimit interpretation. Its author information, funder and competing-interest declarations follow the confirmed authorship details. The methods and acknowledgements identify the public data, software and AI use. The repository and technical issue reproduction package remain private.
[Compiled manuscript](../manuscript/cycle4.pdf) · [LaTeX source](../manuscript/cycle4.tex) · [Scientific acceptance](cycle4-gates.md) · [Literature positioning](cycle4-literature.md) · [Independent reproduction](cycle4-reproduction.md) · [HERMES regression](hermes-reproduction-cycle4.md).
