# Methodology

DRAGON2 propagates the nuclear spectra. HERMES integrates gas-weighted hadronic production along sightlines through separate atomic and molecular gas maps. Fermitools applies exposure, the PSF and energy migration on the native count grid. The comparison preserves common lepton and source templates within each pair. Each full or source-retained likelihood is optimized separately with nonnegative amplitudes.

The primary design compares a tied nonnegative mixture of atomic gas, the original radial-conversion molecular template and an independently folded constant-CO template with the same mixture allowed four independent reconstructed-energy amplitudes. The independently folded alternative IC shape is available in both. Positive radial-minus-conventional deviance favors the conventional member. The pixelwise difference of the two losses is additive over all fitted cells. Its paired shift uses identical photons and includes the effect of nuisance coefficients refitted elsewhere on the sky.

The early and late photon sets are disjoint. The archive verifier checks their sum against five-year SOURCE per native bin. The frozen transport gate requires stable sign, at most 25 deviance units absolute drift, and at most 10 per cent relative drift at the finer level. The component rule requires both relative count-shape drift and per-band total drift within two per cent.

Graph tests use independent epochs, fixed retained geometry and refitted Poisson pairs for each calibrated generating model. Physically grouped holdouts test whether model labels generalize beyond simulated fluctuations around familiar templates. TeV comparisons use matched sky bounds with survey-specific masks. The public IceTracks test conditions on declination strata and removes the RA-uniform mode.

- [Manuscript](../submission/release/MNRAS_Manuscript_RihaanShah.pdf)
- [Evidence and interpretation audit](../reports/release-claim-audit.md)
- [Production models and detector processing](../reports/cycle4-reproduction.md)
- [Reproduction](reproduction.md)
