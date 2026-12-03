"""Check the native data underlying the regional LAT and TeV morphology figures."""

from hashlib import sha256
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "results/publication"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture(autouse=True)
def scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))


def test_signed_poisson_deviance_retains_zero_observations():
    from plot_regional_lat import signed_residual

    counts, mean = [0, 2, 1, 8], [2, 2, 3, 2]
    expected = [-2, 0, -np.sqrt(2 * (2 + np.log(1/3))), np.sqrt(2 * (-6 + 8*np.log(4)))]
    np.testing.assert_allclose(signed_residual(counts, mean), expected, atol=1e-14)
    with pytest.raises(ValueError, match="positive means"):
        signed_residual([1], [0])


def test_regional_boundaries_orientation_and_mask_interfaces():
    from plot_regional_lat import AXIS_LONGITUDE, CENTRES, geometry, mask_edges, region_slice

    seen = set()
    for centre in CENTRES:
        iy, ix = region_slice(centre)
        indices = set(range(ix.start, ix.stop))
        assert len(indices) == 22 and iy.stop - iy.start == 16 and not seen & indices
        assert AXIS_LONGITUDE[ix].mean() == centre
        seen.update(indices)
        wcs, corners, error = geometry(centre)
        assert corners.shape == (16, 22, 16, 2) and error < 1e-9
        x, y = wcs.world_to_pixel_values([(centre+1) % 360, centre % 360], [0, 1])
        assert x[0] < 0 and y[1] > 0
        mask = np.ones((16, 22), dtype=bool)
        mask[7, 10] = False
        assert mask_edges(corners, mask).shape == (4, 5, 2)


def test_regional_counts_and_likelihood_closure_both_epochs():
    from plot_regional_lat import inputs_and_audit

    plotted, computed, co = inputs_and_audit(ROOT)
    archive = read(ARCHIVE / "regional_lat.json")
    for name, total in (("early", 354978), ("late", 505654)):
        data = plotted[name]
        observed = computed["epochs"][name]
        expected = archive["epochs"][name]
        keep = data["keep"]
        assert data["counts"][:, keep].sum() == total == observed["retained_photons"]
        assert np.isnan(data["residuals"][:, ~keep]).all() and np.isnan(data["shift"][~keep]).all()
        np.testing.assert_allclose(observed["expected_counts_tied_and_four_band_conventional_radial"],
                                   total, atol=0.03, rtol=0)
        for key in ("tied_and_four_band_contrast", "global_shift", "band_total", "band_by_longitude"):
            np.testing.assert_allclose(observed[key], expected[key], atol=1e-8, rtol=0)
        assert sum(each["preference_shift"] for each in observed["regions"]) + observed[
            "outside_region_preference_shift"] == pytest.approx(observed["global_shift"], abs=1e-9)
    assert co.shape == plotted["early"]["keep"].shape


def test_native_tev_fits_energy_and_unit_conversion(tmp_path):
    from plot_galactic_gamma import fits_intensity

    field = np.linspace(1., 12., 12)
    unit = u.Unit("1 / (J m2 s sr)")
    column = fits.Column(name="intensity", format="D", unit=unit.to_string("fits"), array=field)
    layer = fits.BinTableHDU.from_columns([column])
    for key, value in dict(NSIDE=1, ORDERING="RING", COORDSYS="G", ENERGY=u.TeV.to(u.J)).items():
        layer.header[key] = value
    source = tmp_path / "native.fits"
    fits.HDUList([fits.PrimaryHDU(), layer]).writeto(source, checksum=True)
    energy, converted = fits_intensity(source, 1)
    assert energy == pytest.approx(1.)
    np.testing.assert_allclose(converted, field * u.TeV.to(u.J) / 10000., rtol=1e-13)


def test_native_line_of_sight_components_and_projection_conserve_flux():
    from plot_galactic_gamma import CHANNELS, FLUX_TOLERANCE, projection_grid

    native = read(ARCHIVE / "gamma_native.json")
    rendered = read(ARCHIVE / "gamma_projection.json")
    density = read(ROOT / "results/cycle4/emission/calibrated_base_1024/hadronic_h2_emission.json")
    assert native["calibrated_density_sha256"] == density["density_sha256"]
    assert native["co_profile"] == density["co_ring_profile"] and not native["attenuated"]
    assert set(native["original_fits_sha256"]) == set(CHANNELS)
    path = ARCHIVE / "gamma_components.npz"
    assert sha256(path.read_bytes()).hexdigest() == native["portable_components_sha256"]
    with np.load(path) as bank:
        assert bank["nside"] == 128 and bank["energy_TeV"] == pytest.approx(1., abs=2e-7)
        hp = HEALPix(nside=128, order="ring")
        _, latitude = hp.healpix_to_lonlat(np.arange(hp.npix))
        low_b = np.abs(latitude.to_value(u.deg)) < 5
        for name, keys in (("pion", CHANNELS[:2]), ("ic", CHANNELS[2:])):
            field = bank[keys[0]] + bank[keys[1]]
            proof = rendered["component_maps"][name]
            assert np.isfinite(field).all() and (field > 0).all()
            assert 4*np.pi*field.mean() == pytest.approx(proof["native_solid_angle_integral"], rel=1e-13)
            assert field[low_b].sum()/field.sum() == pytest.approx(
                proof["fraction_in_latitude_band_5_deg_native_centre_selection"], rel=1e-13
            )
            change = proof["projected_solid_angle_integral"]/proof["native_solid_angle_integral"] - 1
            assert abs(change) < FLUX_TOLERANCE
    _, mask, cells, weights = projection_grid(4, width=1024)
    assert cells.size == mask.sum() and np.all(weights > 0)
    assert weights.sum() == pytest.approx(4*np.pi, rel=2e-4)
    assert rendered["absolute_log_limits"]["pion"] != rendered["absolute_log_limits"]["ic"]


def test_accepted_figure_hashes_and_spectral_figure_relocation():
    baseline = read(ROOT / "submission/revision/review/Figure_Provenance.json")
    frozen = read(ARCHIVE / "frozen_figures.json")
    for new, old in (("fig07_tracks", "fig07_tracks"), ("fig08_worlds", "fig08_worlds"),
                     ("s03_spectra", "fig06_photons")):
        for extension in ("pdf", "png"):
            name = f"{new}.{extension}"
            assert frozen[name] == baseline[old]["sha256"][extension]
            file = ROOT / "submission/publication/figures" / name
            if file.exists():
                assert sha256(file.read_bytes()).hexdigest() == frozen[name]


def test_published_table_uses_the_archived_likelihood_and_projection():
    from write_publication_values import publication_values

    path = ROOT / "manuscript/publication/publication_values.tex"
    expected = publication_values(read(ARCHIVE / "regional_lat.json"), read(ARCHIVE / "gamma_projection.json"))
    assert path.read_text(encoding="utf-8") == expected
    assert all(x in expected for x in ("+364.13", "+442.89", "{62.8}", "{38.7}"))
