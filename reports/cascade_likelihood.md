# What the 2023 IceCube cascade products identify

IceCube's supplementary equations (1)–(4) define a common empirical
right-ascension-scrambled data density \(\tilde D_i\) on the shared event
sample. For each of the three fixed, detector-folded hypotheses let
\(S_{ij}\) denote the signal density and \(\tilde S_{ij}\) its matching
RA-averaged density, with each hypothesis separately normalized to one event.
For total sample size \(N\) and expected counts \(n_j\), the
signal-contaminated estimate satisfies

\[
\tilde D_i = (1-\sum_j n_j/N) B_i + \sum_j(n_j/N)\tilde S_{ij}.
\]

Substitution into the candidate density gives

\[
\log(\mathcal L/\mathcal L_0)=
\sum_i\log\left[1+\sum_j \frac{n_j}{N}
\frac{S_{ij}-\tilde S_{ij}}{\tilde D_i}\right].
\]

The released columns evaluate the final ratio as the spatial ratio minus
the scrambled spatial ratio, multiplied by that template's energy
ratio. This step uses the published empirical background definition and
separate postresponse normalization. Matching event rows alone would not
establish it. Allowing different spectra in the same fit does not permit
averaging the separate spatial and energy factors before multiplication.
Setting the other two counts to zero separately returns the pure
likelihood at every valid count, and the numerical fit checks all three
pure best-fit test statistics. The release notebook's typeset TS
derivation inverts the ratio relative to its own opening definition.
Its executed code and the paper use the positive likelihood-ratio TS.

The observed-event fit uses nonnegative effective count amplitudes, a common
null, and positive evaluated density. The normalized model outside the
observed event sample cannot be checked from the CSV. Pure-template injected
count calibrations need not apply to mixtures, and the released background
histograms are marginal. They do not carry paired test-statistic vectors
or fresh event-level scramble contrasts for calibrating a mixture. The
fit is therefore a conditional diagnostic, with neither a mixture
significance nor a calibrated physical flux decomposition. A published
post-trial detection cannot be recalculated from marginal histograms.
The p-value intervals in the results are nominal binomial trial-count
intervals for the tabulated tails. They exclude histogram edge effects
and any shared empirical-background uncertainty.

The Figure 3 fields represent per-steradian template-conditioned
contributions to test statistics, with one background scramble shipped
for visual comparison. Figure 4 is a hotspot scan, and Figure S9 displays
detector-acceptance-weighted model templates. None supplies the
count-minus-prediction field needed by observational residual tomography.

Sources [IceCube paper and supplement](https://arxiv.org/html/2307.04427),
[public cascade archive](https://doi.org/10.21234/8v5d-rn16).
