from itertools import product

import numpy as np
from numpy.testing import assert_allclose
from scipy.stats import multinomial

from residual_sky.halo import decay_column
from residual_sky.residuals import poisson_residuals
from residual_sky.instruments.icecube_cascade import (fit_pure, log_likelihood_ratio,
                                                        kra_acceptance)
from residual_sky.tomography import energy, laplacian, null_energy_trace, pearson_after_refit


def test_laplacian_energy_and_mask_boundary():
    first, second = np.array([0, 1, 1]), np.array([1, 2, 3])
    weights = np.array([2.0, 3.0, 0.5])
    operator = laplacian(5, first, second, weights, normalize_trace=False)
    field = np.array([2, -1, 3, 1, 543])
    assert_allclose(operator.toarray(), operator.toarray().T)
    assert np.linalg.eigvalsh(operator.toarray()).min() > -1e-12
    assert_allclose(energy(np.ones(5), operator), 0)
    assert_allclose(energy(field, operator), ((field[first]-field[second])**2) @ weights)


def test_exact_noise_trace_after_poisson_normalization_fit():
    null = np.array([0.1, 0.3, 0.6])
    counts = np.array([row for row in product(range(5), repeat=3) if sum(row) == 4])
    probability = multinomial.pmf(counts, 4, null)
    r = pearson_after_refit(counts, null)
    operator = laplacian(3, np.array([0, 1]), np.array([1, 2]), np.array([1.0, 2.0]))
    assert_allclose(np.sum(probability), 1, atol=1e-14)
    assert_allclose(probability @ energy(r, operator), null_energy_trace(operator, null), atol=1e-14)


def test_fixed_template_and_mixture_pure_limits_and_boundary():
    contrast = np.tile([0.4, 0.3, -0.2, -0.1], 120)
    bank = np.column_stack([-contrast, contrast, contrast/2])
    count, ts, alternate = fit_pure(contrast)
    assert_allclose(ts, 2*log_likelihood_ratio([0, count, 0], bank), atol=1e-12)
    assert_allclose(alternate, count, rtol=1e-6)
    assert_allclose(fit_pure(np.full(100, -0.05)), [0, 0, 0])


def test_kra_energy_overlap_integration():
    from residual_sky.instruments.icecube_cascade import LIVETIME_S

    template = np.ones((12, 1))
    left = np.array([10.0])
    area = np.array([[4.0, 2.0]])
    reference, overlap = kra_acceptance(template, left, area, np.array([-1.0, 1.0]),
                                        np.array([9.0, 10.5, 12.0]))
    scale = 4*np.pi*LIVETIME_S/3
    assert_allclose(reference / scale, 4.0)
    assert_allclose(overlap / scale, 3.0)


def test_halo_column_is_local_density_normalized_and_convergent():
    directions = np.array([-1.0, 0.0, 0.99, 1.0])
    for name in ("nfw", "einasto", "burkert"):
        column = decay_column(directions, name)
        assert np.all(np.diff(column) > 0)
        assert_allclose(decay_column(directions, name, density_local=0.8), 2*column, rtol=2e-8)
        assert_allclose(decay_column(directions, name, rtol=1e-9), column, rtol=2e-7)


def test_poisson_residual_sign_zero_and_mask():
    products = poisson_residuals(np.array([0, 3, 2, 50]), np.array([2., 2., 2., 0.]),
                                 np.array([True, True, True, False]))
    assert_allclose(products["difference"], [-2, 1, 0, np.nan], equal_nan=True)
    assert_allclose(products["deviance"][0], -2.0)
    assert products["deviance"][1] > 0 and products["deviance"][2] == 0
    assert not products["valid"][3]
