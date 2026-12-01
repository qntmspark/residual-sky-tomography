"""Regression checks for Cycle 3 attribution and response calculations."""
from pathlib import Path

import numpy as np
import pytest

from residual_sky.cycle3_stats import PoissonDesign
from residual_sky.cycle3_tracks import conditional_kl,conditional_ra,multinomial_injection
from residual_sky.identifiability import fit_components


@pytest.fixture
def scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))


def test_exact_poisson_solver_matches_independent_implementation():
    design=np.array([[3.,.5],[6.,1.],[1.,7.],[2.,4.]])
    n=np.array([4,13,20,13])
    result=PoissonDesign(design).fit(n)
    reference=fit_components(n,design)
    np.testing.assert_allclose(result.scale,reference.scale,rtol=2e-6)
    assert result.kkt_error<2e-7


def test_boundary_template_remains_an_admissible_direction(scripts):
    from graph_cycle3_refit import RegionFit

    x=np.array([[[1.,1.],[1.,2.],[1.,3.],[1.,4.]]])
    anchor=np.array([10.,0.])
    mean=x@anchor
    region=RegionFit.create(x,mean,np.ones(4,bool),anchor)
    outcome,active,_=region.simulate(np.array([[13,11,9,7]]),mean,x)
    full,linear,cone=outcome
    assert active.tolist()==[True,False]
    np.testing.assert_allclose(full,10.,atol=2e-6)
    np.testing.assert_allclose(cone,10.,atol=2e-6)
    np.testing.assert_allclose(linear,[[13,11,9,7]],atol=1e-8)


def test_masked_fit_ignores_excluded_counts_and_extrapolates(scripts):
    from lat_cycle3_atlas import independent_views

    # A source-dominated pixel drives the full fit, but extrapolation
    # from the retained two pixels is unaffected by its observed count.
    x=np.array([[[[1.,0.],[2.,1.],[0.,1.]]]])
    keep=np.array([[True,True,False]])
    lo=np.array([[[3,7,1]]])
    hi=np.array([[[3,7,35]]])
    l=independent_views(lo,x,keep)
    h=independent_views(hi,x,keep)
    np.testing.assert_allclose(l["masked"][1],h["masked"][1],atol=1e-9)
    assert l["masked"][1][0,0,-1]==pytest.approx(1.,abs=2e-5)
    assert h["full"][1][0,0,-1]>10.


def test_conditional_injection_has_positive_support_and_fixed_totals():
    bg=np.array([14,58])
    signal=np.array([[0.,0.,.8,0.],[.2,0.,0.,0.]])
    null=conditional_ra(bg,signal,0.)
    assert np.all(null==.25)
    prob=conditional_ra(bg,signal,2000.)
    np.testing.assert_allclose(prob.sum(axis=1),1.)
    assert np.min(prob)>0.
    rng=np.random.default_rng(172)
    outcome=multinomial_injection(rng,bg,prob,2000)
    np.testing.assert_equal(outcome.sum(axis=-1),np.broadcast_to(bg,outcome.shape[:2]))
    np.testing.assert_allclose(outcome.mean(axis=0),bg[:,None]*prob,atol=.14)
    assert conditional_kl(bg,signal,signal,2000.)==0.
    assert conditional_kl(bg,signal,signal[:,::-1],2000.)>0.


def test_manufactured_hermes_reader_regression(tmp_path,scripts):
    pytest.importorskip("pyhermes")
    from hermes_grid_reproducer import CASES,check,write_fixture

    model=tmp_path/"synthetic.fits"
    coordinates=write_fixture(model,*CASES["nonlinear_offset"])
    measured=check(model,*coordinates)
    for record in measured.values():
        for result in record["strata"].values():
            assert result["max_relative_error"]<2e-6
        assert all(value==0. for value in record["outside_domain_flux"].values())
        assert record["non_node_energy"]["behavior"]=="raises"


def test_km2a_top_hat_matches_power_law_integral(scripts):
    from lhaaso_cycle3_km2a import bin_average

    energy = np.array([1., 4., 25., 100.])
    value = bin_average(5., 21., energy, 2*energy**-2)
    assert value == pytest.approx(2/(5*21), rel=3e-5)
    with pytest.raises(ValueError):
        bin_average(0.9, 21., energy, 2*energy**-2)


def test_stochastic_population_flux_retains_luminosity(scripts):
    from cycle3_populations import ERG_PER_TEV, KPC_CM, flux

    energy = np.geomspace(1., 100., 161)
    source = {"slope": np.array([2.2]), "cutoff": np.array([20.]),
              "distance": np.array([1.4]), "lumin": np.array([2.5e34])}
    spectrum = flux(source, energy)[0]
    luminosity = (np.trapezoid(energy*spectrum, energy) * ERG_PER_TEV *
                  4*np.pi*(KPC_CM*source["distance"][0])**2)
    assert luminosity == pytest.approx(source["lumin"][0], rel=1e-12)


def test_car_area_projection_preserves_constant_intensity(scripts):
    from astropy import units as u
    from astropy.io import fits
    from fermi_cycle2_models import geometry
    from lat_cycle3_foregrounds import average_cylindrical_pixels

    layer = fits.BinTableHDU.from_columns([
        fits.Column(name="TFLOAT", format="E", unit="GeV^-1 m^-2 s^-1 sr^-1",
                    array=np.full(12, 2., dtype=np.float32)),
    ])
    layer.header.update({"NSIDE": 1, "ORDERING": "RING", "COORDSYS": "G",
                         "ENERGY": (1*u.GeV).to_value(u.J)})
    lon, lat, area, _ = geometry(30.)
    with fits.HDUList([fits.PrimaryHDU(), layer]) as model:
        energy, values, flux_errors = average_cylindrical_pixels(model, 1, lon, lat, area, 4)
    np.testing.assert_allclose(energy, [1000.])
    np.testing.assert_allclose(values, 2e-7, rtol=1e-12)
    np.testing.assert_allclose(flux_errors, [0.], atol=1e-12)
