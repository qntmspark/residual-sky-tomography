# Public-data availability and provenance

The [data manifest](../data_manifest.yaml) records native formats, units,
geometry, response use and per-file SHA-256 ledgers. Raw products remain in
the local cache. Observatory data and model predictions are attributed to
their original releases.

## What the public likelihoods support

| Instrument | Verified acquisition | Scientifically supported use in this cycle |
|---|---|---|
| IceCube 2023 cascade | Official 26 MiB archive, CRC checked. Its README, published result tables and every CSV/notebook path are recorded in the member inventory. KRAγ 5/50 files were retrieved via the Zenodo API and checked against archive MD5 values. | Fixed-template likelihoods, nominal pure-fit significances and flux scales, response diagnostics, and a conditional observed-data mixture. |
| IceCube tracks | Official Dataverse v3 metadata. The 14 event and 14 uptime tables, four effective-area tables, four joint smearing tables, PNG response figures and corrected README were obtained. Original CSV formatting used Dataverse's documented download option. | Public SkyLLH point-source benchmark, conditional response normalization checks, and effective-area and livetime projection. |
| Fermi LAT | HEASARC Pass 8 photons and weekly spacecraft files for mission weeks 010–013, 4FGL-DR4 v35 FITS, v32 XML, the extended-source archive, and FSSC benchmark FITS and XML. The extended-source archive has 22 image templates and one FITS table that passed structural verification. Installed the Fermitools response and calibration packages in WSL. | Validated event selection, count binning and exposure. The benchmark source fit converged. Several fit parameters differ from the archived output. The benchmark sample and Galactic pilot remain independent analysis configurations. |
| LHAASO KM2A | Collaboration supplemental tables S2 and S3 in arXiv 2305.05372v2. | Published spectrum fits. No count map or full likelihood is defined by these tables. |
| LHAASO WCDA | The APS supplement endpoint returned HTTP 403. The authors' arXiv v2 HTML contains the full supplemental numerical tables. The v4 source tar contains `anc/Mask.txt` with exclusion circles. | Published WCDA spectrum fits from six inner and four outer points. The revised KM2A bins accompanying those tables overlap a different event selection and are omitted from the WCDA fit. |
| HAWC | The direct 3HWC survey archive delivered the point-source FITS map after the index intermittently returned 502 in browser access. | 3HWC source and aperture diagnostic. The survey assumes a point source spectrum with index 2.5. |
| H.E.S.S. | The collaboration's MPI-HD mirror delivered both apertures of five map products and the source catalog. | Public source and spatial-filter context. Native release has no independent count/background/IRF triple for the requested diffuse fit. |
| KM3NeT and ANTARES | Read primary analysis products and their documented sensitivity and sky regions. | Published consistency comparisons only. No likelihood for a new Galactic Ridge template was established in this cycle. |
| Galactic gas | HI4PI full NHI and Planck PR2 Commander CO and thermal dust maps. | Atomic and molecular graph labels and control permutation. Dust is a separate archived tracer available for later robustness work. |
| HERMES | Zenodo v2 BaseModel archive and six Gamma-Optimized Min photon components. | Physically separated Galactic predictions for hadronic, IC, and bremsstrahlung contributions. True-sky predictions require a measurement operator. |

The HAWC November 2026 literature check included the 4HWC source-catalog
preprint and the HAWC–IceCube Galactic Centre study. No released likelihood
and complete response matching the latter was found in the archives examined.
The downloaded 3HWC survey product remains useful for source-mask diagnostics.
[4HWC](https://arxiv.org/abs/2602.00263), [HAWC–IceCube](https://arxiv.org/abs/2609.22577).

The IceCube 2023 collaboration correspondence supplied in the mandate is
consistent with the public archive inspection. The archived event IDs
index likelihood tables without event coordinates. The fit is reproducible
with the released sufficient numerical columns for single templates. A
detector-level likelihood for arbitrary cascade templates needs inputs
that are not in the available archive.
