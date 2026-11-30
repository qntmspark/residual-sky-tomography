# Limitations of the execution cycle

- Full joint detector-level inference requires spatial and spectral responses
  and compatible background likelihoods for each observation. The 2023 cascade
  products expose one-dimensional fixed-template fits and correlated
  observed-event contrasts. Paired draws from the empirical null ensemble and
  a response for arbitrary new signal morphologies are unavailable. The 2023
  and DR2 IceCube releases are used as complementary analyses.
- IceTracks-DR2 selects muon tracks for point-source searches. The ideal
  RA projection uses true directions, effective area and season livetime.
  It ignores the reconstructed-angle, energy and angular-error covariance
  and gives neither a sensitivity nor a flux attenuation factor. The
  empirical declination-and-energy PDF requires a signal-subtracted
  extension for broad morphologies.
- The Fermi Galactic pilot has 2,692 selected events and a sparse
  higher-energy bin. It has counts and exposure. A physical foreground
  ensemble, complete point and extended-source treatment, migration and
  PSF response, and nuisance fit are still required at this sky scale.
  The point-source calibration data use a separate smaller field. Its
  regenerated source maps and refit yield signed residuals with the archived
  model. Three of eight fitted parameter values differ from the released
  fitted XML by more than 3%. The example terminal output uses another model
  configuration, with mapping details in the research status.
- WCDA and KM2A measurements come from overlapping regions, heterogeneous
  masks and known reconstruction assumptions. Covariance between bins,
  between sky profiles and spectra, and between analysis releases is
  unavailable in the examined products. Gaussian scaling fits are
  conditional on the tested assumptions about systematic covariance.
- HAWC 3HWC and HGPS aperture maps are filtered summaries. Their spatial
  transfer functions and overlap matter for diffuse emission. The
  downloaded maps support comparison of catalog-source neighborhoods,
  with restrictions on absolute large-scale emission.
- The graph experiment uses a static, single-band synthetic sky with
  a single free background scale and one realization of each input shape.
  It does not estimate source-population classification accuracy. Its fixed
  tests cover false-positive calibration, three signal fractions and two
  angular response widths. It lacks migration, source leakage, variable source
  populations, realistic mixed injection and multi-instrument coverage.
- The astronomical tracer graphs have matched candidate edges and total
  weight, with different effective weighted degrees and angular scales.
  Additional weight matching and independent gas/CRI foreground ensembles
  are needed before testing observational graph significance.
- Decay profile calculations treat prompt emission and a finite cored
  central pixel approximation. No particle mass, branching-ratio or
  lifetime inference is supported here.
