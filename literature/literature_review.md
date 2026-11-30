# Literature and novelty review

Search cutoff is 30 November 2026. The initial audit used arXiv primary texts, publisher
records and supplements, collaboration and archive releases, NASA ADS bibliographic
searches, and INSPIRE-HEP extended-source and diffuse-emission records. Searches combined
Galactic diffuse emission, gamma-ray and neutrino templates, hadronic source populations,
TeV halos, transport, and graph sky maps. The audit gives strongest weight to studies
that use the same released data or the same class of inference. Its scope is a
targeted primary-source review of the pilot, and an exhaustive priority claim remains open.

## Observational evidence and closest competitors

- IceCube's ten-year cascade analysis uses separate fixed \(\pi^0\), KRAγ5, and KRAγ50
  templates with signal subtraction from a right-ascension-scrambled data PDF.
  The strongest template reached 4.71σ locally, and the study reported 4.5σ after
  its trials treatment. The fitted responses permit common event diagnostics and
  separate fixed-template reproductions. The public release includes the inputs
  for the likelihood-ratio slices and summary figures. [Science](https://doi.org/10.1126/science.adc9818),
  [arXiv supplement](https://arxiv.org/html/2307.04427), [NASA ADS record](https://ui.adsabs.harvard.edu/abs/2023Sci...380.1338I/abstract),
  [public data](https://doi.org/10.21234/8v5d-rn16).
- IceCube's 2023 dedicated track search already tested extended Galactic sources.
  DR2 then makes 2008–2022 track candidates and season-binned responses public.
  The 17 November 2026 paper revision separates internal Galactic study products
  from validation with the public response. Harvard Dataverse v3 retains the v2
  energy and declination bin fixes and corrects the README time standard to UTC.
  The repository describes the release as a point-source dataset. [Extended track search](https://arxiv.org/abs/2307.07576),
  [INSPIRE record](https://inspirehep.net/literature/2677617), [IceTracks-DR2 v2 paper](https://arxiv.org/html/2605.19040v2),
  [DR2 v3 data](https://doi.org/10.7910/DVN/MMIIZA), [SkyLLH v26.1.0](https://github.com/icecube/skyllh/releases/tag/v26.1.0).
- Earlier studies already decomposed the TeV–PeV budget with multiple surveys,
  constructed gamma-ray-motivated neutrino predictions, and tested unresolved
  leptonic and hadronic contributions. They establish the conventional comparison
  for the current question. [Fang & Murase](https://arxiv.org/abs/2307.02905),
  [Fang et al.](https://doi.org/10.1038/s41550-023-02128-0),
  [LHAASO–IceCube diffuse study](https://doi.org/10.1103/PhysRevD.108.L061305),
  [diffuse and pulsar-halo study](https://doi.org/10.1038/s41550-024-02221-y).
- Roberts, Cholis, Hooper and Jain (12 June 2026) explicitly fit LHAASO gamma-ray
  and IceCube neutrino fluxes jointly. Their models combine diffuse transport,
  unresolved leptonic TeV halos and possible Galactic neutrino sources, with
  alternate CR models and IceCube conditioned fluxes. This is the closest
  published-as-preprint measurement-level target. It rules out priority claims
  based on jointly testing those components alone. [Primary preprint and appendices](https://arxiv.org/html/2606.14848v1).
- The competing cosmic-ray-sea interpretation in 2507.07083 demonstrates that
  the assumed parent spectrum and transport model materially affect population
  conclusions. Compare predictions in the same survey masks and normalization
  conventions, with the same released observable. [Cosmic-ray sea preprint](https://arxiv.org/abs/2507.07083).
- Alfaro et al. (v3, 9 November 2026) fit HAWC Galactic-centre emission including
  a diffuse component and form a physically linked neutrino template. They report
  a 90% upper limit roughly 12 times their nominal neutrino model. This overlaps
  directly with a physically linked Galactic-centre consistency test. [HAWC–IceCube study](https://arxiv.org/html/2609.22577v3).
- KM2A measures a source-masked Galactic spectrum and spatial profiles and
  explicitly uses angular power in the supplementary response treatment.
  WCDA extends diffuse measurements toward lower energy, with different source
  masks and spectral coverage. The collaboration's comparison finds inner-plane
  spectral softening near 30 TeV. The spectrum/profile products reuse observations
  and need a supported covariance or one prespecified projection. [KM2A](https://doi.org/10.1103/PhysRevLett.131.151001),
  [KM2A supplemental spectra and angular power](https://arxiv.org/html/2305.05372v2#Sx1.SS4),
  [WCDA](https://doi.org/10.1103/PhysRevLett.134.081002),
  [WCDA revision](https://arxiv.org/abs/2411.16021).
- HAWC's diffuse strip measurements, source catalog and Galactic-centre
  observations have different sky domains and source models. H.E.S.S. gives
  independent Galactic-centre evidence and a survey of overlapping aperture
  quantities. An HGPS map pixel is an aperture-based estimator with correlated
  neighbours and filtered large-scale sensitivity. [HAWC diffuse analysis](https://doi.org/10.3847/1538-4357/ad00b6),
  [H.E.S.S. PeVatron](https://doi.org/10.1038/nature17147),
  [HGPS article](https://doi.org/10.1051/0004-6361/201732098), [HGPS files](https://www.mpi-hd.mpg.de/hfm/HESS/hgps/).
- The 2026 ARCA results cover 640 live days in four detector configurations.
  The Galactic Ridge spectral fit has limited constraining power. Use the
  published limits in the original region and spectral convention. ANTARES
  provides an additional southern-sky comparison in its own region and
  acceptance. [KM3NeT](https://arxiv.org/abs/2608.06163),
  [ANTARES Galactic Ridge](https://arxiv.org/abs/2212.11876).
- Fermi-LAT diffuse model comparisons show how gas, CR source distribution,
  radiation fields and halo scale change residuals. The FSSC describes its
  v07 interstellar model as a point-source background product and rules out
  use as a medium- or large-scale diffuse model. Use it to verify tool execution,
  and validate separated physical components against independent tracers and
  alternative diffuse models before interpreting Galactic residuals.
  [LAT diffuse study](https://arxiv.org/abs/1202.4039),
  [FSSC response and background models](https://fermi.gsfc.nasa.gov/ssc/data/access/lat/BackgroundModels.html).

## Physical modelling

- Transport should be parameterized in rigidity and Galactic coordinates,
  projected with gas and radiation models, then folded to each instrument.
  GALPROP and DRAGON2 provide independent transport approaches and N/Z species
  treatment. KRAγ introduces radial transport hardening. HERMES supplies sky
  integration and separated gamma-ray predictions, with published foreground
  comparisons spanning to PeV energies. [GALPROP propagation](https://doi.org/10.1086/306470),
  [DRAGON2](https://doi.org/10.1088/1475-7516/2017/02/015),
  [KRAγ diffuse prediction](https://arxiv.org/abs/1504.00227),
  [HERMES](https://doi.org/10.1051/0004-6361/202140801),
  [PeV foreground comparisons](https://doi.org/10.1051/0004-6361/202243714).
- Inclusive hadronic kernel choices are material near cutoffs and threshold.
  Define per-flavor versus all-flavor intensity, account for nuclear composition,
  integrate the parent spectrum, and apply attenuation to the photon channel.
  A gamma-ray excess from inverse Compton can track source regions without
  corresponding neutrino emission. [Kelner, Aharonian & Bugayov](https://doi.org/10.1103/PhysRevD.74.034018),
  [Kafexhiu et al.](https://doi.org/10.1103/PhysRevD.90.123014),
  [Kappes et al.](https://doi.org/10.1086/508936),
  [Galactic photon attenuation](https://doi.org/10.1103/PhysRevD.94.063009),
  [HAWC Geminga and Monogem halos](https://doi.org/10.1126/science.aan4880).
- TeV population selection is a function of source extension, spectrum, flux
  and exposure. Population luminosity functions and leakage can move the
  inferred diffuse normalization and contribute to anisotropy.
  [Unresolved source contribution](https://arxiv.org/abs/2501.02720),
  [source spectral diversity](https://doi.org/10.1103/k5dp-5str).
- Prompt decay scales with the column of dark matter. Transported gamma-ray
  products and high-mass yields require attenuation, cascades, channel-specific
  spectra and electroweak corrections. Lifetime inference is outside the pilot's
  valid scope. [Decay constraints with cascades](https://doi.org/10.1088/1475-7516/2012/10/043),
  [IceCube decay limits](https://doi.org/10.1140/epjc/s10052-018-6273-3),
  [high-energy particle yields](https://arxiv.org/abs/2007.15001).

## Statistical and graph precedent

- Spherical harmonics, masked pseudo-spectra, and cross-spectra already provide
  spatial diagnostics. Different sky windows, beams and covariances change their
  sampling distribution. Conventional matched filters are the required
  comparator for known detector-folded morphologies. [MASTER mask coupling](https://arxiv.org/abs/astro-ph/0105302),
  [HEALPix](https://doi.org/10.1086/427976).
- Graph Dirichlet energies, Moran-type spatial weighting, graph wavelets and
  graph operators on HEALPix predate this study. List et al. already
  applied Bayesian graph convolutions to Fermi Galactic-centre component
  discrimination. This is a particularly close precedent for the use of a
  graph in gamma-ray separation. Mishra-Sharma and Cranmer's simulation-based method
  also uses graph layers and explicitly studies misspecification. [Moran spatial autocorrelation](https://doi.org/10.1093/biomet/37.1-2.17),
  [Shuman et al.](https://doi.org/10.1109/MSP.2012.2235192),
  [Hammond et al. graph wavelets](https://arxiv.org/abs/0912.3848),
  [DeepSphere](https://arxiv.org/abs/1810.12186),
  [List et al.](https://doi.org/10.1103/PhysRevLett.125.241102),
  [Mishra-Sharma and Cranmer](https://doi.org/10.1103/PhysRevD.105.063017).
- Real Milky Way analyses show that foreground misspecification can mimic
  source signatures and halo-like components. Subtracting a covariance trace
  corrects the mean of a quadratic statistic under a defined noise model. A
  deterministically mislabeled foreground stays in the residual mean. Boundary
  amplitudes and nuisance-dependent alternatives require empirical calibration.
  [Leane & Slatyer](https://doi.org/10.1103/PhysRevD.102.063019),
  [Buschmann et al. foreground mismatch](https://doi.org/10.1103/PhysRevD.102.023023),
  [Cash likelihood](https://doi.org/10.1086/156922),
  [Self & Liang boundaries](https://doi.org/10.1080/01621459.1987.10478472),
  [Talts et al. simulation-based calibration](https://arxiv.org/abs/1804.06788).

## Claim supported by this review

Candidate originality lies in testing fixed, physically conditioned graph
weights on **signed detector-space residuals after nuisance refitting**, with
matched angular and latitude controls, explicit covariance subtraction and
comparison against a forward template test on independently generated
foreground-error ensembles. The graph, wavelet mathematics, trace identity,
joint messenger fitting and source/transport discrimination each have
antecedents. No literature result reviewed here establishes that the proposed
combination improves discrimination for these data. Coverage of the novelty
search and the empirical discrimination gate remain open.
