# Numerical and production validation

## Foreground attribution

The 16 additional late retained fits use the same events, nuisance columns, positivity constraints, coalition convention and tolerances. The six detector templates from the additional central angular step replace the corresponding matched-tier gas components. All eight coalitions were refitted for each transport member. Conventional and radial gains are 1599.66911 and 1156.42983 deviance units. The differential allocations are 151.93251 atomic, 94.37480 original molecular and 196.93196 constant CO. Their sum is 443.23928.

| Sample | Atomic gas (%) | Original molecular gas (%) | Constant CO (%) |
|---|---:|---:|---:|
| Early, matched | 28.71 ± 2.55 | 23.81 ± 1.66 | 47.48 ± 2.41 |
| Late, matched | 34.48 ± 1.92 | 21.13 ± 1.22 | 44.39 ± 1.89 |
| Late, central refinement | 34.28 ± 1.95 | 21.29 ± 1.24 | 44.43 ± 1.94 |

Uncertainties are local conditional standard deviations in percentage points. The propagation retains the covariance between components and their shared normalization. The comparison uses 354,978 early and 505,654 late source-retained photons on the matched 1024 tier. The refined row is a numerical sensitivity check. [Coalitions](../../../results/revision/attribution_late_refined.json) · [Fractional covariance](../../../results/revision/attribution_fractions.json)

Both late source-retained endpoints pass the additional angular check at −200.76 and +242.48. The matched-tier tied calculation had a 10.7574 per cent relative miss. The late full-region tied contrast is +21.68 at the additional tier, with 17.57 absolute and 81.05 per cent relative drift. The central step uses native molecular NSIDE 2048 inside two degrees, atomic NSIDE 512 there, and existing maps outside the strip. [Refinement receipt](../../../results/validation/late_refinement.json)

## Figure calculations

- Figure 3d uses all four reconstructed energy bands and the same retained native CAR cells. The signed 10-degree cells sum to 364.12500252 deviance units. [Longitude decomposition](../../../results/revision/fig03_decomposition.json)
- Figure 4 integrates sky intensity by solid angle and sums expected detector counts. The peak absolute latitude shifts remain 0.007273 for PSF0 and 0.001303 for PSF3. [Apertures](../../../results/revision/fig04_apertures.json)
- Figure 7a uses the native 9.999999082 TeV slice. Figure 7b contains 235 valid zeros and no missing table cells. The collapsed conventional and radial expectations are 246.96375 and 278.90648 unit-amplitude tracks. The equatorial cell solid angle is 0.00727221 sr. The conditioned maximum native row sum in absolute value is 3.31e-18. The equatorial display conserves expected counts and retains all signed amplitudes. The separate full-stratum benchmark remains 0.422 at 250 preconditioning tracks. [Track verification](../../../results/revision/fig07_verification.json)

## Independent checks

- The clean archive reproduced all 48 coalition fits. The largest optimization deviance discrepancy was 0. The largest original paired global contrast discrepancy was 1.47e-11. Maximum local differences were 4.44089e-16 after independent optimization and 4.44e-16 when evaluating recorded coefficients.
- The reviewer ZIP reproduced Figures 3, 4 and 7 byte for byte in PDF and PNG. A separate production-data run reproduced Figures 5, 6 and 8 byte for byte. Native event identities and aggregate counts reproduced the baseline audit exactly.
- The pinned reviewer environment passed 30 focused regressions. Native Python passed 61. The pinned HERMES CTest suite passed 32. The hosted checks exercise the portable data products. [Reproduction receipt](../../../results/revision/clean_reviewer_verification.json)
- The clean LaTeX archive regenerated the 17-page article, 11-page supplement and cover letter with identical extracted text and rendered pages. The article has 8 figures with alternative text, 7 tables and 71 references. The three ZIP manifests verify 275 individual files. The reviewer archive is 49.6 MB. [Clean TeX receipt](../../../results/revision/clean_latex_and_checksums.json) · [Checksums](../SHA256SUMS.txt)
