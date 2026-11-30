# Graph residual calibration

For fixed symmetric \(L\) and \(r=m+\epsilon\), with
\(\mathrm{E}[\epsilon]=0\) and covariance \(C\),

\[
\operatorname{E}[r^{\mathsf T} L r]
=m^{\mathsf T}Lm+\operatorname{tr}(LC).
\]

This identity follows by expanding the quadratic and writing the noise term as
a trace. For a baseline shape \(p\) with one fitted free total, independent
null Poisson counts conditioned on the measured total \(N>0\) are
multinomial. Their fitted Pearson residuals have exactly
\(C=I-vv^{\mathsf T}\), where \(v_i=\sqrt{p_i}\). The code computes the
null graph energy as \(\mathrm{tr}(L)-v^{\mathsf T}Lv\), and its unit test
enumerates every count outcome in a small conditional example.

For additional nuisance coefficients the covariance changes. In an
identified interior linearization of a Poisson fit, the standardized
residual is projected by \(I-X(X^{\mathsf T}X)^{-1}X^{\mathsf T}\),
with whitened model derivatives \(X\). Smoothing, uncertainty in
fitted foregrounds, active bounds, data-adaptive graph weights and
misspecification require a different analytic covariance or a
whole-pipeline refit Monte Carlo. Approximation error in \(C\) can
shift the statistic, and the trace correction cannot remove a
nonzero systematic residual mean.

The baseline pilot projects a positive synthetic intensity through
exposure and a spherical PSF, applies the spatial mask, draws Poisson
counts and refits the total in each realization. It compares angular
energy, a joint scan of angular energy and two physical graph contrasts,
and a max scan of four nuisance-projected matched scores. Independent
training and calibration batches fix scaling and the 5% scan cutoffs.
Held-out intervals quantify binomial Monte Carlo uncertainty. Tracer and
halo graphs have identical candidate edge positions and equal total
weight. A latitude-stratified permutation tests the information in
gas labels beyond the plane gradient.

At the 3.5% injected count level the matched scores are more sensitive
for each of the four injected shapes. The matched statistic also
rejects frequently under the gas error constructed to have exactly the
same expected detector counts as the transport alternative. This
equality makes the distributions identical for every statistic of the
current observations. A physical association requires independent
foreground constraints or a measurable additional messenger or
energy signature. The graph incurs a sensitivity cost here, and the
low rejection under some foreground errors has to be read alongside
its low power for true alternatives.
