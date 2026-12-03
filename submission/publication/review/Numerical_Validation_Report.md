# Numerical and production validation

## LAT count closure and foreground attribution

The native event rerun reproduced the previous audit exactly. The first and second epochs contain 390,096 and 556,607 photons on the full count grid and 354,978 and 505,654 on the source-retained grid. There are zero duplicated event keys within or across epochs. The disjoint full count cubes add bin for bin to the five-year SOURCE cube. [Event audit](../../../results/validation/epoch_events.json)

| Retained sample | Tied contrast | Four-band contrast | Reversal |
|---|---:|---:|---:|
| Early, matched | −178.84 | +185.28 | +364.12500252 |
| Late, matched | −184.29 | +258.60 | +442.89014893 |
| Late, central refinement | −200.76 | +242.48 | +443.23928 |

| Sample | Atomic gas (%) | Original molecular gas (%) | Constant CO (%) |
|---|---:|---:|---:|
| Early, matched | 28.71 ± 2.55 | 23.81 ± 1.66 | 47.48 ± 2.41 |
| Late, matched | 34.48 ± 1.92 | 21.13 ± 1.22 | 44.39 ± 1.89 |
| Late, central refinement | 34.28 ± 1.95 | 21.29 ± 1.24 | 44.43 ± 1.94 |

All eight gas-freedom coalitions were independently fitted for each transport member and epoch or refinement. The 16 refined late optima yield conventional and radial improvements of 1599.66911 and 1156.42983 deviance units. Conditional uncertainties are marginal standard deviations in percentage points and retain the covariance among terms and with the shared denominator. The constant-CO allocation is the largest within the tested foreground design. [Refined coalitions](../../../results/revision/attribution_late_refined.json) · [Fractional covariance](../../../results/revision/attribution_fractions.json)

Both late source-retained endpoints pass the adjacent refinement. The original matched late tied endpoint missed the 10 per cent relative criterion at 10.7574 per cent. The late full-region tied contrast is +21.68 at the additional tier, with 17.57 absolute and 81.05 per cent relative drift. [Refinement receipt](../../../results/validation/late_refinement.json)

## Regional and all-sky figure checks

- In order of decreasing longitude, the three regional changes are +125.24080, +115.89745, +84.23237 deviance units in the early sample and +129.82100, +142.39768, +95.33532 in the late sample. Adding the respective outside shifts closes the full retained footprint. The 16 native reconstructed channels and the 10-degree longitude partitions recover both global changes. Masked and zero-count channels were checked directly. The tangent-plane boundary round trip differs by at most 1.14e-13 degrees. [Regional receipt](../../../results/publication/regional_lat.json)
- Figure 4 uses the same true-sky and folded-count operands. The peak absolute latitude shifts are 0.007273 for PSF0 and 0.001303 for PSF3. The accepted Figures 7 and 8 are within the 20 byte-identical frozen figure assets, including the two copies of the former spectral figure now in S3. [Apertures](../../../results/revision/fig04_apertures.json) · [Frozen files](../../../results/publication/frozen_figures.json)
- Four native HERMES intensity maps on the calibrated conventional propagation grid share the 0.999999908 TeV energy coordinate and Galactic RING NSIDE 128. The solid-angle integrals of the displayed pion-decay and IC maps differ from their native sums by 0.04818 and 0.000477 per cent, both below 0.1 per cent. The second-resolution check changes the native integral by 0.0761 per cent for atomic emission, 1.1362 per cent for molecular emission, 0.00313 per cent for CMB scattering, and 0.00151 per cent for ISRF scattering when computed at NSIDE 128 relative to NSIDE 64. The separate absolute colors use the same physical units. [Native emission](../../../results/publication/gamma_native.json) · [Projection](../../../results/publication/gamma_projection.json)

## Independent rebuilds

- The extracted reviewer ZIP reproduced all 48 coalitions. Maximum optimization deviance discrepancy was 0. Maximum original independent global contrast drift was 1.47e-11. Maximum local drift was 4.44e-16 after independent optimization and 4.44e-16 at recorded coefficients. The additional central tier reproduced the archived contrast and pass or fail decisions. [Clean reviewer receipt](../../../results/publication/clean_reviewer_verification.json)
- The reviewer build reproduced Figures 3, 4 and 6 byte for byte as both PDF and PNG. The pinned reviewer environment passed 37 focused regressions. Native Python passed 68 tests and the corrected HERMES build passed 32. [Python](../../../results/publication/native-python-regressions.log) · [HERMES](../../../results/publication/native-hermes-regressions.log)
- The extracted LaTeX ZIP reproduced the 17-page manuscript, 12-page supplement and cover letter with identical extracted text and rendered pixels. The article has 8 figures with alternative text, 7 tables and 71 verified references. The three ZIP manifests cover 299 files. The reviewer ZIP is 53.4 MB. [Clean compilation](../../../results/publication/clean_latex_and_checksums.json) · [File checksums](../SHA256SUMS.txt)
