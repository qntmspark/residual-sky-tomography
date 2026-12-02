
"""Scientific regression checks for the release refit and visualization."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(autouse=True)
def use_scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))


def test_local_poisson_terms_and_additivity():
    from lat_final_profile import local_contrast
    from scipy.special import xlogy

    y = np.array([0, 2, 7, 10, 40000000])
    base = np.array([1.0, 3.0, 8.0, 7.5, 40000000.0])
    radial = np.array([1.2, 1.0, 9.0, 6.0, 40000001.0])

    def saturated_difference(mu):
        return 2 * (mu - y + xlogy(y, y / mu))

    observed, derivative = local_contrast(y, base, radial)
    independently = saturated_difference(radial) - saturated_difference(base)
    np.testing.assert_allclose(observed, independently, atol=2e-8, rtol=0)
    np.testing.assert_allclose(observed.sum(), independently.sum(), atol=2e-8)
    np.testing.assert_allclose(derivative, -2*np.log(radial/base), atol=2e-15)
    assert observed[0] == pytest.approx(.4)
    _, extreme = local_contrast(np.array([1.]), np.array([1e100]), np.array([1e-100]))
    np.testing.assert_allclose(extreme, [400*np.log(10.)])
    with pytest.raises(ValueError, match="positive means"):
        local_contrast(y, -base, radial)


def test_longitude_and_energy_partition_is_disjoint_and_closes():
    from lat_final_profile import masks

    shape = (16, 2, 3)
    spatial = np.eye(3, dtype=bool)
    bank = {"counts": np.ones(shape), "region_off_plane": np.ones((2, 3), bool),
            "region_no_center": np.ones((2, 3), bool)}
    for name, bitmap in zip(("west", "inner", "east"), spatial):
        bank[f"region_{name}"] = np.broadcast_to(bitmap, shape[-2:])
    groups = masks(bank)
    cells = [v for k, v in groups.items() if "_band" in k]
    np.testing.assert_array_equal(np.sum(cells, axis=0), np.ones(np.prod(shape)))
    values = np.arange(np.prod(shape)) - 21
    assert sum(values[m].sum() for m in cells) == values.sum()
    bank["region_west"] = bank["region_inner"]
    with pytest.raises(ValueError, match="partition"):
        masks(bank)


def test_four_band_template_order_and_positive_physical_mixtures():
    from lat_cycle4_production import supported_fit
    from lat_final_profile import design

    cube = (16, 2, 3)
    band = np.broadcast_to((np.arange(16)//4)[:, None, None], cube).ravel()
    rng = np.random.default_rng(84)
    hi, h2, co, ic = rng.integers(1, 20, size=(4, *cube)).astype(float)
    expanded = "gas_and_spectral"
    bank = {"names": np.array(["hadronic_hi", "hadronic_h2", "isotropic"]),
            "nuisance": np.ones((*cube, 1)), "alternate_ic": ic}
    for m, scale in (("base",1.),("radial",2.)):
        bank[m] = np.stack([scale*hi,h2],axis=-1)
        bank[f"{m}_constant_co"] = co
    left, names = design(bank,"base",expanded)
    right, radial_names = design(bank,"radial",expanded)
    tied, tied_names = design(bank,"base","physical_mixture")
    assert names == radial_names
    assert names[:12] == [f"{k}_band{i+1}" for k in tied_names[:3] for i in range(4)]
    assert names[-2:] == tied_names[-2:] == ["isotropic","alternate_ic"]
    np.testing.assert_array_equal(left[:,12:],right[:,12:])
    for i in range(3):
        block = left[:,4*i:4*i+4]
        np.testing.assert_allclose(block.sum(axis=1),tied[:,i])
        for j in range(4):
            assert not block[band != j,j].any()
    coefficients = np.arange(1., 15.)
    counts = (left @ coefficients).round()
    for choice in (left,right):
        fitted = supported_fit(counts, choice)
        assert np.all(fitted.scale >= 0)
        assert np.all(choice @ fitted.scale > 0)


@pytest.mark.parametrize(("coarse","fine","passed"),[(-275.,-250.,True),(-275.01,-250.,False),
         (-220.,-200.,True),(-220.01,-200.,False),(5.,-5.,False),(-164.46,-184.29,False)])
def test_frozen_refinement_edges(coarse,fine,passed):
    from lat_cycle4_production import contrast_gate

    config = {"contrast_absolute_drift_max":25.,"contrast_relative_drift_max":.1}
    assert contrast_gate(coarse,fine,config)["passes"] == passed


def test_astronomical_coordinates_and_explicit_solid_angle():
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from lat_cycle4_matched import grid
    from astropy.io import fits
    from astropy.wcs import WCS
    from plot_final_figures import bounds, car_strip, grouped

    w = WCS(naxis=2)
    w.wcs.ctype = ["GLON-CAR","GLAT-CAR"]
    w.wcs.crval = [0.,0.]
    w.wcs.crpix = [2.,2.]
    w.wcs.cdelt = [-1.,1.]
    hdu = fits.PrimaryHDU(np.zeros((3,3)),header=w.to_header())
    sky = grid(hdu)
    np.testing.assert_allclose((sky.galactic.l.deg[1]+180)%360-180,[1,0,-1],atol=1e-10)
    np.testing.assert_allclose(bounds(hdu),[1.5,-1.5,-1.5,1.5],atol=1e-10)
    gc = SkyCoord(l=0*u.deg,b=0*u.deg,frame="galactic").icrs
    assert gc.ra.deg == pytest.approx(266.405,abs=.001)
    assert gc.dec.deg == pytest.approx(-28.936,abs=.001)
    latitude_edges = np.deg2rad(np.linspace(-90.,90.,721))
    per_pixel_sr = np.deg2rad(.25)*np.diff(np.sin(latitude_edges))
    assert 1440*per_pixel_sr.sum() == pytest.approx(4*np.pi)
    assert per_pixel_sr[359] > 50*per_pixel_sr[0]
    field = np.arange(720*1440).reshape(720,1440)
    np.testing.assert_array_equal(car_strip(field,np.array([179.875,-179.875]),np.array([-89.875,89.875])),
                                  field[np.ix_([0,719],[0,1439])])
    uniform_true_flux = car_strip(np.ones_like(field),np.arange(-179.875,180.,.25),
                                 np.arange(-89.875,90.,.25))
    assert (uniform_true_flux * per_pixel_sr[:,None]).sum() == pytest.approx(4*np.pi)
    counts = np.arange(16*4).reshape(16,2,2)
    assert grouped(counts).sum() == counts.sum()


def test_band_integral_matches_power_law_and_zero_boundary():
    from plot_release_figures import integral_piecewise

    e = np.array([10.,20.,40.])
    spectra = np.array([2./e,1./e**2,np.zeros(3)]).T
    np.testing.assert_allclose(integral_piecewise(e,spectra,10.,40.),
                               [2*np.log(4),1/10-1/40,0.],atol=1e-12)
