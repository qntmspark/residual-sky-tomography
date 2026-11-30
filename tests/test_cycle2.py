from pathlib import Path

from astropy import units as u
from astropy.io import fits
from astropy_healpix import HEALPix
import numpy as np
import pytest
from scipy.sparse.csgraph import laplacian

from residual_sky.graph_methods import (bilinear, gaussian_quadratic_moments,
                                       graph_ridge, spectral_filters)
from residual_sky.identifiability import (fit_components, nuisance_basis, perpendicular,
                                         poisson_kl, poisson_nll)


def test_poisson_multicomponent_recovers_constructed_optimum():
    templates=np.array([[4.,1.],[2.,3.],[1.,5.],[6.,2.]])
    known=np.array([2.,3.])
    n=(templates@known).astype(int)
    fit=fit_components(n,templates)
    np.testing.assert_allclose(fit.scale,known,rtol=2e-6)
    np.testing.assert_allclose(fit.conditional_covariance@fit.information,np.eye(2),atol=1e-10)
    assert fit.rank==2 and fit.kkt_error<1e-6


def test_profile_likelihood_has_constructed_minimum_and_support():
    a=np.array([[4.,1.],[2.,3.],[1.,5.],[6.,2.]])
    n=(a@[2,3]).astype(int)
    vals=[fit_components(n,a[:,:1],fixed=a[:,1]*ratio).negative_log_likelihood
          for ratio in (2.5,3,3.5)]
    assert vals[0]>vals[1] and vals[2]>vals[1]
    assert np.isinf(poisson_nll([1.],[0.]))


def test_boundary_and_rank_deficient_components():
    templates=np.array([[1.,3.],[2.,1.],[4.,1.]])
    fit=fit_components(np.array([2,4,8]),templates)
    assert fit.scale[1]<1e-6
    superposed=np.column_stack((templates[:,0],3*templates[:,0]))
    fit=fit_components([2,4,8],superposed)
    assert fit.rank==1
    np.testing.assert_allclose(fit.mean,[2,4,8],atol=2e-5)


def test_whitened_projection_is_rank_aware_and_idempotent():
    x=np.array([[1,3,0],[1,3,0],[0,0,2],[0,0,2]],dtype=float)
    basis=nuisance_basis(x)
    assert basis.shape==(4,2)
    residual=perpendicular([3,1,3,7],basis)
    np.testing.assert_allclose(x.T@residual,0,atol=2e-14)
    np.testing.assert_allclose(perpendicular(residual,basis),residual,atol=2e-14)
    assert residual@residual==pytest.approx(10)


def cycle_graph():
    return laplacian(np.array([[0,1,0,1],[1,0,1,0],[0,1,0,1],[1,0,1,0]],dtype=float))


def test_graph_filters_match_direct_eigensolution():
    from scipy.sparse import csr_matrix
    l=cycle_graph()
    x=np.array([.2,1,2,4.])
    eig,space=np.linalg.eigh(l)
    component=space.T@x
    smooth,band=spectral_filters(csr_matrix(l),x,(3,12))
    np.testing.assert_allclose(smooth,space@((1-eig/4)**12*component),atol=1e-13)
    np.testing.assert_allclose(band,space@(((1-eig/4)**3-(1-eig/4)**12)*component),atol=1e-13)
    np.testing.assert_allclose(graph_ridge(csr_matrix(l),x,.6),np.linalg.solve(np.eye(4)+.3*l,x))


def test_independent_split_zero_noise_bias_and_shared_signal():
    from scipy.sparse import csr_matrix
    rng=np.random.default_rng(81)
    l=csr_matrix(cycle_graph())
    signal=np.array([.2,-.1,.5,-.6])
    x,y=rng.normal(size=(2,45000,4))
    cross=bilinear(x,l,y)
    observed=bilinear(x+signal,l,y+signal)
    assert abs(cross.mean()) < 4*cross.std()/np.sqrt(len(cross))
    assert abs(observed.mean()-bilinear(signal,l,signal)) < 4*observed.std()/np.sqrt(len(observed))


def test_gaussian_quadratic_moments_and_masked_noise():
    l=cycle_graph()
    c=np.diag([.3,.4,.2,.8])
    m=np.array([0.,1.,0.,2.])
    expected,variance=gaussian_quadratic_moments(l,c,m)
    rng=np.random.default_rng(17)
    r=rng.multivariate_normal(m,c,65000)
    values=np.sum((r@l)*r,axis=1)
    assert values.mean()==pytest.approx(expected,rel=.02)
    assert values.var()==pytest.approx(variance,rel=.04)


def test_exact_degeneracy_and_added_channel():
    a=np.array([[2.,0.,5.]])
    assert poisson_kl(a,a.copy())==0
    assert poisson_kl(a,np.array([[2.,0.,0.]]))==np.inf
    added=poisson_kl([6.],[8.])
    both=poisson_kl([2.,0.,5.,6.],[2.,0.,5.,8.])
    assert both==pytest.approx(added)
    assert added>0


def test_finite_hermes_cube_reprojects_units_and_preserves_isotropic_flux(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from fermi_cycle2_models import geometry, project

    nside = 4
    layers = [fits.PrimaryHDU()]
    for energy, intensity in ((3.0, 7.0), (10.0, 13.0)):
        column = fits.Column(name="TFLOAT", format="D", unit="GeV^-1 m^-2 s^-1 sr^-1",
                             array=np.full(12 * nside**2, intensity))
        layer = fits.BinTableHDU.from_columns([column])
        layer.header.update({"NSIDE": nside, "ORDERING": "RING", "COORDSYS": "G",
                             "ENERGY": (energy * u.GeV).to_value(u.J)})
        layers.append(layer)
    ll, bb, area, _ = geometry(3)
    axis, values, conservation = project(fits.HDUList(layers), nside, ll, bb, area)
    np.testing.assert_allclose(axis, [3000, 10000])
    np.testing.assert_allclose(values.mean(axis=(1, 2)), [7e-7, 13e-7])
    np.testing.assert_allclose(conservation, 0, atol=1e-12)


def test_neutrino_template_uses_log_energy_interpolation(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from dr2_reconstructed import hermes_importance

    grid = HEALPix(nside=4, order="ring")
    axis = np.array([1e4, 1e5])
    sky = np.broadcast_to((axis / 1e4)[:, None]**-2, (2, grid.npix))
    sampled = np.array([1e4, 2e4, 6e4, 1e5])
    angles = np.linspace(0.0, 1.0, len(sampled))
    out = hermes_importance(angles, angles, sampled, {"trial": (grid, axis, sky)})
    np.testing.assert_allclose(out["trial"], (sampled / 1e4)**0.6)
