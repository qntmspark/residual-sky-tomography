"""Signed diagnostics for valid Poisson count and model maps."""

import numpy as np
from scipy.special import xlogy


def poisson_residuals(counts, mean, mask=None):
    counts, mean = np.asarray(counts), np.asarray(mean, dtype=float)
    if counts.shape != mean.shape:
        raise ValueError("Count and model grids differ")
    selected = np.ones(counts.shape, dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
    if selected.shape != counts.shape:
        raise ValueError("Mask and count grids differ")
    if np.any(selected & ((mean < 0) | ((mean == 0) & (counts > 0)))):
        raise ValueError("Selected observation is outside the Poisson model support")
    valid = selected & np.isfinite(mean) & (mean>0) & np.isfinite(counts)
    if np.any(counts[valid] < 0):
        raise ValueError("Poisson counts require nonnegative integers")
    if np.any(counts[valid] != np.floor(counts[valid])):
        raise ValueError("Poisson counts require nonnegative integers")
    n, mu = counts[valid], mean[valid]
    delta = n-mu
    deviance = np.maximum(0, 2*(xlogy(n, n/mu)-delta))
    products = {name: np.full(counts.shape, np.nan) for name in ("difference", "pearson", "deviance")}
    products["difference"][valid] = delta
    products["pearson"][valid] = delta/np.sqrt(mu)
    products["deviance"][valid] = np.sign(delta)*np.sqrt(deviance)
    return {**products, "valid": valid}
