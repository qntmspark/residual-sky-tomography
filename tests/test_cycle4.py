"""Numerical and statistical invariants for the transport production workflow."""
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))


def test_transport_gate_checks_absolute_relative_and_direction(scripts):
    from lat_cycle4_production import contrast_gate

    config={"contrast_absolute_drift_max":25.,"contrast_relative_drift_max":.1}
    assert contrast_gate(-200.,-220.,config)["passes"]
    assert not contrast_gate(-2000.,-2030.,config)["passes"]
    assert not contrast_gate(-1.,-3.,config)["passes"]
    assert not contrast_gate(1.,-3.,config)["same_sign"]


def test_disjoint_partition_design_shares_physics_and_separates_background(scripts):
    from lat_cycle4_production import Selection,joint_design

    keep=np.array([[True,False]])
    count=np.array([[[5,2]]])
    fields={"PSF0":Selection(count,{},Path("."),keep,(),{"retained":keep}),
            "PSF1":Selection(2*count,{},Path("."),keep,(),{"retained":keep})}
    a=np.array([[[[3.,2.],[2.,1.]]]])
    y,x,columns=joint_design({"PSF0":a,"PSF1":2*a},("hadronic_hi","isotropic"),
                             "retained",fields)
    assert columns==("hadronic_hi","isotropic_PSF0","isotropic_PSF1")
    np.testing.assert_array_equal(y,[5,10])
    np.testing.assert_allclose(x,[[3.,2.,0.],[6.,0.,4.]])


def test_track_pooling_and_conditional_background(scripts):
    from dr2_cycle4_validation import pool,statistical_rank,true_ra

    a=np.arange(2*24*3*3*72).reshape(2,24,3,3,72)
    b=pool(a)
    assert b.shape==(2,12,3,1,24)
    assert int(a.sum())==int(b.sum())
    assert 1350<statistical_rank(1500)<=1500
    bg=np.array([60.,100.])
    signal=np.array([[.1,.3,.05],[.2,.15,.2]])
    for case in ("uniform_plugin","decontaminated_total","harmonic_zero","harmonic_quadrature"):
        p=true_ra(bg,signal,200.,case)
        np.testing.assert_allclose(p.sum(axis=1),1.)
        assert np.all(p>0)


def test_equal_solid_angle_pixel_mask_covers_expected_galactic_window(scripts):
    from lat_cycle4_matched import fractional_geometry

    longitude,latitude=np.meshgrid([14.5,15.5,16.5,17.5],[-5.5,-4.5,0.5,5.5])
    mask=fractional_geometry(longitude,latitude,(15,17),np.zeros((0,3)))
    np.testing.assert_array_equal(mask,[[0,0,0,0],[0,1,1,0],[0,1,1,0],[0,0,0,0]])


def test_legacy_manufactured_file_contents(scripts):
    from astropy.io import fits

    record=Path(__file__).resolve().parents[1]/"results/cycle4/hermes/nonlinear_offset.fits"
    with fits.open(record,checksum=True) as h:
        assert h[0].header["RMIN"]==1.25
        assert h["PROTON"].data.shape==(5,6,5)
        np.testing.assert_allclose(h["PROTON"].data[0,0,0],13.36625,rtol=1e-6)


def test_fixed_contribution_refit_matches_poisson_stationarity(scripts):
    from lat_cycle4_production import supported_fit

    fit=supported_fit(np.array([32,17,8]),np.array([[2.,0.],[1.,0.],[.5,0.]]),
                      fixed=np.array([12.,7.,3.]))
    np.testing.assert_allclose(fit.scale,[10.,0.],rtol=1e-6)
    assert fit.deviance<1e-9
    assert fit.active.tolist()==[True,False]


def test_split_lat_source_maps_preserve_response_and_source_extensions(scripts,tmp_path):
    from astropy.io import fits
    from lat_cycle4_fold import merge_source_map_parts

    response=tmp_path/"source_maps.fits"
    fits.HDUList([fits.PrimaryHDU(np.ones((2,2))),fits.ImageHDU(name="EBOUNDS")]).writeto(response)
    parts=[tmp_path/f"source_maps.fits_{i}.fits" for i in range(2)]
    for i,source in enumerate(parts):
        fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(np.full((2,2),i+3),name=f"source_{i}")]).writeto(source)
    target=merge_source_map_parts(response,parts,tmp_path/"joined.fits")
    with fits.open(target) as h:
        assert [part.name for part in h]==["PRIMARY","EBOUNDS","SOURCE_0","SOURCE_1"]
        np.testing.assert_array_equal(h["SOURCE_1"].data,np.full((2,2),4))
