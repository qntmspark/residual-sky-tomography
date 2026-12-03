# Residual-sky tomography of the Milky Way

**Foreground dependence and the limits of cosmic-ray transport inference**

[![Scientific regressions](https://github.com/qntmspark/residual-sky-tomography/actions/workflows/scientific-regressions.yml/badge.svg?branch=main)](https://github.com/qntmspark/residual-sky-tomography/actions/workflows/scientific-regressions.yml)

Rihaan Shah · Unaffiliated · [ORCID 0009-0001-4672-5483](https://orcid.org/0009-0001-4672-5483)

This project tests whether Galactic diffuse emission distinguishes cosmic-ray transport models after foregrounds and detector response are accounted for. It uses DRAGON2 and HERMES particle and radiation models, forward-folded Fermi-LAT photons, graph diagnostics over independently observed epochs, and comparisons with LHAASO and public IceCube track products.

[![Native 1 TeV Galactic pion-decay and inverse-Compton intensity](submission/publication/figures/fig06_emission.png)](docs/figures.md)

## Findings

- In 354,978 early source-retained LAT photons, the radial-minus-conventional deviance changes from **−178.84 to +185.28** with four independent energy bands per gas shape. Both refinement gates pass. The conventional fit improves by 1315.93 and the radial fit by 951.80.
- The disjoint late sample repeats the retained sign reversal, **−184.29 to +258.60** across 505,654 photons. The expanded endpoint passes. The tied endpoint has a 10.76 per cent relative change in the original refinement step. The tied contrast is -200.76 at the additional central tier and passes the adjacent-level gate with 8.21% relative drift.
- Released and regenerated transported particle grids favor opposite members. The fits compare complete physical models, including their injection and calibration. Positivity limits and correlated molecular columns constrain the interpretation of fitted amplitudes. Order-averaged refits assign the largest differential contribution to constant CO in both matched epochs and after the additional late central-plane refinement.
- Angular edges give stronger cross-epoch coherence than gas edges in the lowest band. Two physically held-out provenance groups give balanced accuracy 0.50. Matched GeV and TeV regions require different hadronic multipliers in the tested models, and the conditioned public-track response provides weak separation of photon-normalized transport shapes.

## Manuscript and supporting material

| Artifact | Links |
|---|---|
| Paper | [Manuscript](submission/publication/editorial/MNRAS_Manuscript_RihaanShah.pdf) · [Supplement](submission/publication/editorial/MNRAS_Supplementary_Material.pdf) · [LaTeX source](submission/publication/editorial/MNRAS_LaTeX_Source.zip) |
| Figures | [Gallery](docs/figures.md) · [Review PDF](submission/publication/review/MNRAS_Figure_Review.pdf) · [Figures ZIP](submission/publication/review/MNRAS_Figures.zip) |
| Reproduce | [Reviewer package](submission/publication/review/MNRAS_Reviewer_Reproducibility.zip) · [Instructions](docs/publication-reproduction.md) · [Numerical validation](submission/publication/review/Numerical_Validation_Report.md) |
| Review | [Methodology](docs/methodology.md) · [Evidence audit](submission/publication/review/Scientific_Claim_Audit.md) · [Scientific limits](docs/limitations.md) · [Release audit](submission/publication/review/Remaining_Blockers.md) |

## Quick start

With Python 3.12, run these commands from this checkout or from a clean extraction of the reviewer ZIP.

~~~sh
python -m pip install -r requirements-lock.txt -e .
OPENBLAS_NUM_THREADS=1 python scripts/verify_release_profiles.py --refit
python scripts/plot_publication_figures.py --only 3 4 6 --out reproduced
~~~

The commands independently optimize both epochs in the full and retained domains at both original tiers, and reconstruct the regional atlas, response figure and TeV morphology maps from archived numerical arrays. The badge covers the lightweight GitHub workflow. [Native regeneration](docs/publication-reproduction.md) lists the separate steps for DRAGON2, HERMES, Fermitools and the other figures.

## Repository organization

- [Manuscript](manuscript) contains the current and prior LaTeX sources.
- [Submission](submission) contains compiled manuscripts, figures and reproducibility archives.
- [Library](src), [scripts](scripts), [configs](configs) and the Snakefiles contain analysis and native workflows.
- [Results](results), [reports](reports) and [manifests](data/manifests) contain numerical products, verification and source provenance.
- [Research history](CHANGELOG.md) links to earlier cycles.

## Citation and data

Cite Rihaan Shah, *Residual-sky tomography of the Milky Way: foreground dependence and the limits of cosmic-ray transport inference*, research manuscript and software v0.5.0, and cite the instrument and software sources used by the result. [Citation metadata](CITATION.cff) · [Data availability](DATA_AVAILABILITY.md) · [Third-party terms](THIRD_PARTY_NOTICES.md)

The [v0.5.0 research package](https://github.com/qntmspark/residual-sky-tomography/releases/tag/v0.5.0) is a private author-review draft. The [public-release audit](submission/publication/review/Remaining_Blockers.md) records the remaining permission and history requirements.
