# Numerical validation

## Independent observation and foreground attribution

The early and late native event tables share zero event keys. Their selected counts sum exactly to the five-year SOURCE cube in every bin. The retained samples contain 354,978 and 505,654 photons. At the common 1024 tier, the radial-minus-conventional deviance changes from −178.84415 to +185.28085 in the early sample and from −184.28624 to +258.60391 in the late sample. [Event and count receipt](../../results/validation/epoch_events.json)

| Epoch | Atomic gas | Original molecular gas | Constant CO | Total change |
|---|---:|---:|---:|---:|
| Early | 104.53968 | 86.70318 | 172.88215 | 364.12500 |
| Late | 152.68962 | 93.59565 | 196.60488 | 442.89015 |

All entries are differential Shapley allocations in deviance units. The largest improvement belongs to constant CO in both fits. Atomic gas changes the most between epochs. The local Poisson covariance conditions on the fitted templates and active constraints. [Early receipt](../../results/validation/attribution_early.json) · [Late receipt](../../results/validation/attribution_late.json)

## Additional late angular tier

HERMES computes H I at native NSIDE 512 and both molecular shapes at NSIDE 2048 within two degrees of the plane. The pre-existing intensity is used outside that strip. All six templates are independently folded through the late Fermi-LAT SOURCE response. The frozen drift limits are 25 deviance units and 10 per cent of the finer absolute contrast, with unchanged sign.

| Domain | Fit | Existing tier | Additional tier | Absolute drift | Relative drift | Same sign | Pass |
|---|---|---:|---:|---:|---:|:---:|:---:|
| Full | Tied | +39.25 | +21.68 | 17.57 | 81.055% | Yes | No |
| Full | Four bands | +517.58 | +500.01 | 17.58 | 3.515% | Yes | Yes |
| Retained | Tied | -184.29 | -200.76 | 16.47 | 8.206% | Yes | Yes |
| Retained | Four bands | +258.60 | +242.48 | 16.12 | 6.650% | Yes | Yes |

The largest relative template shape and band-total changes are 0.4376% and 0.1279%. The largest directly reconstructed scaled gradient across the eight new individual fits is 1.81e-07. The individual objectives, fit shifts and checks against direct Poisson evaluation are archived. The original 10.7574 per cent tied-retained refinement miss remains part of the record. [Native folds and fits](../../results/validation/late_refinement.json) · [Component provenance](../../results/validation/native_components.json)

## Clean extraction and rendering

- Both epochs, both domains and both original angular tiers were independently optimized from the reviewer ZIP. The largest global contrast discrepancy was 7.11e-08. The largest optimized local-cell difference was 0.000237679, with an acceptance tolerance of 0.002. Evaluating the recorded coefficients gave a maximum cell discrepancy of 1.42e-14, with tolerance 10⁻⁹.
- The 32 independently refitted coalitions agreed in deviance to 3.09e-08. The maximum difference between the reproduced differential Shapley allocations was 1.27e-08. The maximum reproduced additional-tier contrast discrepancy was 1.23e-08.
- The clean installation regenerated Figure 3 and passed 22 focused scientific regressions. The native Python suite passed 53 tests. The separate pinned HERMES CTest suite passed 32 tests. The hosted workflow covers the compact archived calculations. [Refit receipt](../../results/validation/clean_reviewer_verification.json) · [Python results](../../results/validation/native-python-regressions.log) · [HERMES results](../../results/validation/native-hermes-regressions.log)
- Independent LaTeX extraction reproduced the text and rasterized output of all four PDFs page for page. The MNRAS article has 17 pages, 8 figures with alternative text, 7 main tables and 71 references. Its abstract has 179 words in the extracted text. The supplement has 12 pages. All font resources in the PDFs contain embedded forms.
- The three extracted ZIPs passed 257 individual file checksum comparisons. The reviewer archive is 41.3 MB. [Compilation and archive receipts](../../results/validation/clean_latex_and_checksums.json) · [Publication checks](../../results/validation/publication_validation.json) · [Release checksums](SHA256SUMS.txt)
