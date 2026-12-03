"""Verify plotted coordinates, numerical closure and refined foreground attribution."""

import itertools
import json
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
REVISION = ROOT / "results/revision"


@pytest.fixture(autouse=True)
def scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))


def test_ra_wrap_native_orientation_and_cell_integral():
    from plot_mnras_tracks import native_mollweide, native_render_mesh

    sky = np.arange(2 * 72, dtype=float).reshape(2, 72)
    x, y, projected = native_mollweide(sky, 270.)
    # At the left edge RA is 90 degrees from below, and runs left-to-right in declining RA.
    np.testing.assert_array_equal(projected[0], sky[0, np.r_[np.arange(17, -1, -1), np.arange(71, 17, -1)]])
    np.testing.assert_array_equal(projected[1] - projected[0], 72)
    assert projected.sum() == sky.sum()
    np.testing.assert_allclose(np.sin(y), [-1, 0, 1])
    tx, ty, paint = native_render_mesh(x, y, projected, 3)
    omega = np.diff(np.sin(ty))[:, None] * np.diff(tx)[None, :]
    np.testing.assert_allclose(np.sum(paint * omega) / (4*np.pi/sky.size), sky.sum(), rtol=1e-14)
    np.testing.assert_array_equal(paint[::3, ::3], projected)
    with pytest.raises(ValueError, match="seam"):
        native_mollweide(sky, 271.)


def test_track_collapse_actual_tensor_and_conditioning():
    from plot_mnras_tracks import native_mollweide, track_fields

    bank = ROOT / "results/cycle4/tracks/response_82034/flavored_response.npz"
    record = json.loads(bank.with_suffix(".json").read_text())
    counts, residual, _ = track_fields(bank, record["expected_unit_amplitude_track_counts_by_stratum"])
    with np.load(bank) as arrays:
        independent = np.stack([sum(np.einsum("tsdear->dr", arrays[f"{m}_{c}"])
                                    for c in ("hi", "h2")) for m in ("conventional", "radial")])
    np.testing.assert_allclose(counts, independent, rtol=1e-12)
    np.testing.assert_allclose(counts.sum(axis=(1,2)), [246.9637456492637, 278.9064793958537], rtol=1e-13)
    np.testing.assert_allclose(residual.sum(axis=1), 0, atol=1e-17)
    raw = counts[1] / counts[1].sum() - counts[0] / counts[0].sum()
    np.testing.assert_allclose(np.ptp(raw - residual, axis=1), 0, atol=1e-17)
    np.testing.assert_allclose([residual.min(),residual.max()],
                               [-.0019119129358253504, .020525963096763265], atol=1e-14, rtol=0)
    np.testing.assert_allclose(native_mollweide(residual, 270.)[2].sum(axis=1), 0, atol=1e-17)


def test_effective_area_positive_zero_and_missing_cells():
    from plot_mnras_tracks import area_grid, digest

    path = REVISION / "IC86_effectiveArea.csv"
    # A synthetic missing cell remains NaN and a published zero remains zero.
    e, d, toy = area_grid([[3.,4.,-90.,0.,0.], [3.,4.,0.,90.,25.], [4.,5.,0.,90.,6.]])
    np.testing.assert_array_equal(e, [1, 10, 100])
    np.testing.assert_array_equal(d, [-90, 0, 90])
    assert toy[0,0] == 0 and np.isnan(toy[1,0]) and toy[0,1] == 25
    _, _, actual = area_grid(np.loadtxt(path))
    assert actual.shape == (34,50) and (actual == 0).sum() == 235 and np.isfinite(actual).all()
    assert digest(path) == "d4eb0489931f0644889a9c16bd6fcd8d7789d778b813940b5972a9c0bdb8fd0a"


def test_panel_3d_bin_orientation_all_bands_and_closure():
    from plot_mnras_figures import longitude_decomposition
    from plot_release_figures import early_fields

    cube = np.full((16, 24, 180), np.nan)
    cube[2, 1, 0] = 5
    cube[7, 1, 9] = -3
    cube[8, 12, 10] = 4
    cube[15, 22, -1] = 7
    edges, rows, total = longitude_decomposition(cube)
    np.testing.assert_array_equal(edges[:3], [90, 80, 70])
    np.testing.assert_array_equal(rows[:,0], [5,-3,0,0])
    assert total[0] == 2 and total[1] == 4 and total[-1] == 7
    field = early_fields(ROOT/"results/final/profiles/early")[2]
    _, bands, total = longitude_decomposition(field)
    receipt = json.loads((REVISION/"fig03_decomposition.json").read_text())
    np.testing.assert_allclose(bands, receipt["band_sums"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(total, receipt["all_band_sums"], atol=1e-10, rtol=0)
    assert total.sum() == pytest.approx(364.1250025198897, abs=1e-9, rel=0)


def test_panel_4_aperture_and_response_against_native_cells():
    from plot_mnras_figures import aperture_profiles

    with np.load(REVISION/"fig04_components.npz") as f:
        bank = f["components"]
    l, b, longitude, latitude = aperture_profiles(bank)
    record = json.loads((REVISION/"fig04_apertures.json").read_text())
    np.testing.assert_allclose(longitude, record["longitude_C"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(latitude, record["latitude_C"], atol=1e-13, rtol=0)
    for k in range(3):
        col = list(l).index(11.5)
        u, v = [sum(bank[k, t, j, col] * (np.sin(np.deg2rad(b[j]+.5)) -
                 np.sin(np.deg2rad(b[j]-.5)) if k==0 else 1)
                    for j in range(24) if abs(b[j]) < 2) for t in range(2)]
        assert longitude[k,col] == pytest.approx((v-u)/(v+u), abs=1e-13)
        row = list(b).index(4.5)
        u,v = [sum(bank[k,t,row,j] for j in range(180) if abs(l[j])<30) for t in range(2)]
        assert latitude[k,row] == pytest.approx((v-u)/(v+u), abs=1e-13)
    residual = latitude[1:] - latitude[0]
    np.testing.assert_allclose(np.max(abs(residual),axis=1), [.0072726268,.0013027339], rtol=0, atol=2e-7)


def test_fractional_covariance_keeps_shared_denominator():
    from lat_release_attribution import fractions

    d = np.array([2.0, -.4, 3.3])
    factor = np.array([[2.,1.8,.7],[0.,1.7,.4],[0.,0.,.5]])
    result = fractions(d, factor.T @ factor)
    eps = 1e-6
    shifted_plus, shifted_minus = d[:,None] + eps*factor.T, d[:,None] - eps*factor.T
    derivative = (shifted_plus / shifted_plus.sum(axis=0) -
                  shifted_minus / shifted_minus.sum(axis=0)) / (2*eps)
    np.testing.assert_allclose(result["covariance"], derivative @ derivative.T, rtol=1e-8)
    np.testing.assert_allclose(np.asarray(result["covariance"]).sum(axis=0), 0, atol=1e-16)
    assert sum(result["values"].values()) == pytest.approx(1.)


def test_refined_attribution_independent_permutation_oracle_and_endpoint_checks():
    from lat_release_attribution import GASES
    from verify_final_profiles import digest

    record = json.loads((REVISION/"attribution_late_refined.json").read_text())
    refinement = json.loads((ROOT/"results/validation/late_refinement.json").read_text())
    assert record["additional_bank_sha256"] == digest(ROOT/"results/validation/refined_components.npz")
    endpoints = refinement["domains"]["retained"]["profiles"]
    independent = {}
    for name, model in record["models"].items():
        assert len(model["deviance_by_coalition"]) == 8
        for profile in ("physical_mixture","gas_and_spectral"):
            label = "tied" if profile=="physical_mixture" else "+".join(GASES)
            assert model["deviance_by_coalition"][label] == pytest.approx(
                endpoints[profile]["models"][name]["deviance_refined"], abs=2e-5, rel=0)
        av = np.zeros(3)
        for order in itertools.permutations(GASES):
            current = model["deviance_by_coalition"]["tied"]
            active = set()
            for gas in order:
                active.add(gas)
                key = "+".join(g for g in GASES if g in active)
                later = model["deviance_by_coalition"][key]
                av[GASES.index(gas)] += (current - later) / 6
                current = later
        assert all(q["kkt"] <= 2e-6 for q in model["coalition_optimizer"].values())
        independent[name] = av
    shift = independent["conventional"] - independent["radial"]
    np.testing.assert_allclose(shift, [151.9325148,94.3748007,196.9319627], rtol=0, atol=1e-7)
    assert shift.sum() == pytest.approx(443.2392782407551, abs=1e-8, rel=0)
    assert GASES[shift.argmax()] == "constant_co"


def test_caption_contract_against_plotted_quantities():
    drafts = ROOT / "manuscript/revision"
    regions = {name: (drafts/f"{name}.tex").read_text(encoding="utf-8")
               for name in ("results","methods","multimessenger","figure_alt")}
    bands = json.loads((REVISION/"fig03_decomposition.json").read_text())
    track = json.loads((REVISION/"fig07_verification.json").read_text())
    response = json.loads((REVISION/"fig04_apertures.json").read_text())
    assert len(bands["energy_bands_GeV"]) == 4 and "all four reconstructed-energy bands" in regions["results"]
    assert response["labels"][1:] == ["PSF0 expected counts","PSF3 expected counts"]
    assert "response-folded contrast minus its true counterpart" in regions["methods"]
    assert track["tracks"]["transition"] == 1e-4 and r"|\Delta p|\le 10^{-4}" in regions["multimessenger"]
    assert track["tracks"]["Mollweide_center_RA_deg"] == 270 and r"\alpha=270^\circ" in regions["multimessenger"]
    assert "dashed Galactic plane" in regions["multimessenger"] and "equatorial projections" in regions["figure_alt"]
