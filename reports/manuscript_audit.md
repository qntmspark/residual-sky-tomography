# Audit of the June 25, 2026 manuscript

The 31-page PDF by Rihaan Shah is the audited object. SHA-256 is
`08dfd84822371f7010df1af8bb11d5d723d4351f4df247bc096351ab7dcb3278`.
The pasted mandate governs execution. The draft's narrative, algorithms, numerical
examples, pseudocode, and figure captions were reviewed as research material.
Section 7 describes its numbers as outcomes written as if the simulation had run.
The PDF supplies neither executable simulation inputs nor the numerical arrays,
realization counts, or seeds needed to reproduce its benchmarks. This audit uses
page numbers printed in the PDF. All 31 pages were extracted and rendered.

## Equations

| Eq. | Page | Assessment and required treatment |
|---|---:|---|
| 1 | 3 | Neutral pion production and two-photon decay are appropriate schematic channels. Model inclusive yields over a broad parent spectrum. |
| 2 | 3 | Charged pion and muon decay chains are correct charge-conjugate shorthand. Track production flavor and antineutrinos when applying a detector response. Heavy mesons or suppressed muon decay alter the simple flavor story. |
| 3 | 3 | Valid optically thin, isotropic emissivity integral for differential proton number density. Use speed \(v_p\) rather than \(c\) near threshold, explicit nuclear composition, and distance-dependent photon attenuation at high energies. |
| 4 | 3 | Valid all-flavor analogue. Oscillations redistribute flavors and conserve the all-flavor sum. Convolve individual species with the appropriate effective area or state the equal-flavor approximation. |
| 5 | 4 | Local injection rate is valid for the yield at the decay location. Secondary inverse-Compton and cascade photons require a transport operator. |
| 6 | 4 | Factorization is valid for prompt, transparent Galactic emission from a fixed channel and halo. Photon attenuation depends on distance and energy, and cascades can change both direction and spectrum. Extragalactic decays require a redshift integral. |
| 7 | 4 | Standard NFW form. Enforce the local density and a finite halo, and integrate over finite pixels near the cusp. |
| 8 | 4 | Standard Einasto convention with \(r_s=r_{-2}\) and \(\rho_s=\rho(r_s)\). Specify the shape parameter, local density, Solar radius and truncation. Add Burkert as a distinct cored alternative. |
| 9 | 5 | Relevant gamma-ray terms. Separate instrumental background from sky intensities, model resolved and extended sources explicitly, and apply PSF leakage before masking. Include gas phase, dark neutral gas, bubbles and IC uncertainties. |
| 10 | 5 | Atmospheric muons belong in reconstructed-event background. Atmospheric neutrinos require direction- and selection-dependent treatment. RA-derived backgrounds absorb some celestial signal and cannot determine a free isotropic astrophysical level. |
| 11 | 5 | Signed gamma-ray subtraction is well-defined in count space once a baseline is folded and fit. Exposure division alone does not invert dispersion or PSF. |
| 12 | 5 | Same formal definition for neutrinos when a valid observations-minus-model estimator exists. The IceCube 2023 public Figure 3 and Figure 4 products do not furnish this estimator. |
| 13 | 5 | Useful local template expansion. Fit physically linked amplitudes jointly with baseline nuisances in detector space. A transport difference may be signed while the full prediction must remain positive. Add leptonic and source-confusion alternatives. |
| 14 | 5–6 | Normalize intrinsic kernels over solid angle, and include distance and luminosity once. The draft includes the detector PSF here and again in Eq. 22. Use intrinsic profiles here and response only in the forward operator. Propagate population variance and selection. |
| 15 | 6 | Useful phenomenological photon spectrum. A photon cutoff alone does not identify the maximum hadron energy. Infer paired spectra from production kernels and account for attenuation. |
| 16 | 6 | Diffusion plus a local sink is a legitimate restricted equation. Continuous losses are an energy derivative. Add advection, fragmentation, reacceleration and time dependence where material. An escape sink plus boundary escape can duplicate losses. |
| 17 | 6 | Steady-state limit follows from Eq. 16. Specify the diffusion volume and boundary conditions, and check against local CR data and source variability. |
| 18 | 6 | A species-dependent transport calculation should use rigidity relative to a reference rigidity. Energy scaling approximates this only for a fixed ultrarelativistic species. |
| 19 | 6 | Schematic gas weighting. A gamma energy needs an integral over parent rigidity, species and yields. A longitudinal sky coordinate does not specify Galactocentric radius. |
| 20 | 6 | The J-factor times spectrum is a shape for transparent prompt decay. It is not normalized as written. Define the amplitude convention and use nonseparable photon transfer where relevant. |
| 21 | 7 | A fixed offset shifts the pole to a different denominator value and permits unstable sign flips under signed fluctuations. Different PSFs, true-energy bands, sky backgrounds and fitting covariances invalidate an event-pixel ratio. Use a shared latent hadronic component and compare its forward predictions directly. |
| 22 | 7 | Include pixel solid angle for differential intensity, additive reconstructed background, observing time and season-dependent response, and valid masks/exposure. The PSF and energy response can be coupled to event type and angular error. Include migration from outside true-energy/ROI selections. |
| 23 | 7 | Correct Poisson likelihood for conditionally independent disjoint raw bins with nonnegative means. Use unbinned conditional likelihood for public tracks where valid. Overlapping releases and survey-smoothed products require different treatments. |
| 24 | 7 | Gaussian quadratic is valid up to a constant only for a fixed nonsingular covariance. For parameter-dependent covariance include the log determinant. For fitted projections restrict to the supported subspace and retain cross-bin covariance. |
| 25 | 7 | Correct evidence ratio. Require proper priors and include foreground/model uncertainty and prior sensitivity. |
| 26 | 7 | Standard AIC in regular identifiable fits. Simulation-based predictive comparisons are more informative under boundary and misspecification concerns. |
| 27 | 7 | Standard BIC relies on regular likelihood asymptotics. Pixel count is a poor default sample size for smoothed, compressed or correlated maps and weakly identified component models. |
| 28 | 8 | Correct Pearson coefficient on a common mask for nonconstant fields. Shared fit noise, differing beams and masks need explicit treatment. |
| 29 | 8 | Valid descriptive transform with range [0, 2]. Noise alone can raise it, and energy-dependent migration can reduce it. Use matched resolution for diagnostics and simulate the null. |
| 30 | 8 | Correct full-sphere expansion. Preserve pixel window and masked-mode mixing. Flat patches need explicit apodization and WCS treatment. |
| 31 | 8 | Correct rotational average. Calibrate noise and mode coupling and use cross-splits where independence is established. A Galactic plane field is anisotropic. |
| 32 | 8 | Correct combinatorial Laplacian for symmetric nonnegative weights. Keep self-edges out, state isolation and mask handling, and control degree and angular distances. |
| 33 | 8 | Correct Dirichlet energy with each undirected edge counted once. It scales with squared amplitude and total edge weight. Given fixed L, field mean m and covariance C, its expectation is \(m^T L m + \mathrm{tr}(LC)\). The trace alone does not remove foreground bias or data-dependent edge selection. |
| 34 | 9 | The six contiguous gamma bins are toy labels. Instrument windows, reconstructed versus true energy, leakage, exposure and response validity must drive observational bins. |
| 35 | 9 | The four neutrino ranges are truth labels. The final open bin needs a physical integration limit and response support. Muon-energy proxy and neutrino true energy are distinct. |
| 36 | 25 | Two photons have half the pion energy on average for a fixed pion energy. The laboratory distribution is broad. |
| 37 | 26 | Quarter-energy is an order-of-magnitude decay-chain approximation. The primary and secondary neutrino spectra differ. |
| 38 | 26 | A useful approximate energy comparison. Cross sections convolve neighboring parent energies, and photon absorption or a proton cutoff modifies the ratio. |
| 39 | 26 | Approximate power-law inheritance away from structure. Cross-section and yield scaling, nuclear composition, absorption, and flavor treatment affect slopes and normalizations. |
| 40 | 26 | Correct Cash form up to data-only constants. Use its continuous extension at zero observed counts. |
| 41 | 26 | Repeats Eq. 27 and its caveats. |
| 42 | 26 | Correct arithmetic for differences. Does not establish frequentist confidence or independent evidence. |
| 43 | 26 | Sensible local spherical control. Distinguish threshold and bandwidth, remove diagonal terms, and verify connected components and spherical angles. |
| 44 | 26 | Fixed log-column kernel is mathematically valid for positive tracer values. Match angular support and weight scaling, specify censoring/floors and use latitude-matched controls. Projected gas similarity does not give 3D associations. |
| 45 | 27 | Finite angular support plus Galactic-centre and latitude labels yields a valid kernel. It tests a morphology assumption also shared by IC and foreground errors. The draft has no degree/scale matching with Eq. 44. |
| 46 | 27 | Standard symmetric normalized form on positive-degree nodes. With an irregular graph its null vector is \(D^{1/2}\mathbf{1}\), so constant raw fields do not generally have zero normalized energy. Define isolated nodes. |

## Figures and tables

| Item | Page | Assessment |
|---|---:|---|
| Figure 1 | 12 | Conceptual flowchart. Replace the implied separate post-subtraction fit with a forward-count fit and downstream diagnostics, and indicate the availability of each detector product. |
| Figure 2 | 13 | Illustrative counts; no exposure, total event normalization, response configuration, underlying bin arrays, or uncertainties. Retire image. |
| Figure 3 | 13 | Signed residual idea is useful. The map uses an illustrative baseline; no observed or calibrated covariance is supplied. Retire numeric image. |
| Figure 4 | 14 | Toy source knots, broad transport, and halo maps illustrate morphological overlap qualitatively. A single source realization and circular halo do not establish predictive distributions. |
| Figure 5 | 14 | Qualitative tuning demonstrates possible spectral overlap only. No common selection response or amplitude marginalization. |
| Figure 6 | 15 | Displays physically suggestive positive ratio maps for an estimator ill-conditioned on signed data. Drop the ratio as primary evidence. |
| Figure 7 | 15 | A symmetric heat map shows a constructed decorrelation, without calibrated uncertainty, energy migration or M under a fixed morphology. |
| Figure 8 | 16 | Multipole-proxy curves lack transfer, window, normalization and numerical products. Use calibrated pseudo-\(C_\ell\) or a demonstrably valid patch statistic. |
| Figure 9 | 17 | Bars called smoothness increase when the draft expects smoothness, while Eq. 33 decreases. The transformation and graph-weight scales are absent. No classification result is reproducible. |
| Figure 10 | 18 | Illustrative information-criterion rankings. The figure and Table 4 use an incomplete model bank; for example, test transport+halo directly instead of requiring M5 to add a source amplitude for benchmark E. |
| Figure 11 | 19 | Illustrative separation curves with unspecified statistic, detector forecast, ensemble and nuisance model. Do not quote sensitivity. |
| Figure 12 | 20 | Illustrative lifetime curves without particle yields, exposures or calibrated intervals. No lifetime result follows. |
| Table 1 | 10 | Physical expectations; include leptonic and foreground-error alternatives that generate similar signatures. |
| Table 2 | 10 | Input ranges do not specify complete response functions or joint energy/position distributions. The 360 × 120 sky rectangle is a simulation geometry. |
| Table 3 | 22 | Lists useful diagnostics; replace the ratio, stabilize graph scaling, and calibrate their joint use. |
| Table 4 | 22 | Numerical amplitudes, uncertainties, and ΔBIC values are illustrative and withheld from evidence. No ensemble or optimizer outputs accompany them. |
| Table 5 | 25 | Qualitative systematic inventory. Include cross-instrument tracer correlations, dispersion/PSF covariance, time dependence, population variance, and nuisance absorption. |

Appendix D and the Python/Wolfram pseudocode use inconsistent exposure/PSF ordering
and blur count-to-flux inference. Production should fold through the detector operator
in its native coordinates, fit nuisances for each realization, and generate signed
residuals in the available observation space. Section 9 and Appendix F flag several
systematics but supply no executed robustness evidence. The central graph idea survives
as a candidate diagnostic under misspecification, with a clear information limit when
two physical processes induce the same detector-level distribution.
