"""Numerically stable constrained Poisson component optimization for refit ensembles."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy


@dataclass
class Refit:
    scale: np.ndarray
    active: np.ndarray
    kkt_error: float
    deviance: float


class PoissonDesign:
    """Nonnegative amplitudes and fixed count-space derivatives."""

    def __init__(self, templates):
        raw = np.asarray(templates,dtype=float)
        if raw.ndim != 2 or not np.all(np.isfinite(raw)) or np.any(raw < 0):
            raise ValueError("Expected a finite nonnegative count design matrix")
        self.totals = raw.sum(axis=0)
        if np.any(self.totals <= 0):
            raise ValueError("Every component needs support in the fitting region")
        self.normalized = raw / self.totals

    def fit(self, data, start=None, fixed=None):
        y = np.asarray(data,dtype=float)
        a = self.normalized
        if y.shape != a.shape[:1] or np.any(y < 0) or np.any(y != np.floor(y)):
            raise ValueError("Expected nonnegative integer observed counts on the fit grid")
        norm = max(float(y.sum()),1.)
        fixed_counts = np.zeros_like(y) if fixed is None else np.asarray(fixed,dtype=float)
        if fixed_counts.shape != y.shape or np.any(~np.isfinite(fixed_counts) | (fixed_counts<0)):
            raise ValueError("Expected a finite nonnegative fixed contribution")
        offset = fixed_counts/norm
        n = y/norm
        support = n>0
        if np.any(support & (a.sum(axis=1) + offset == 0)):
            raise ValueError("Observed counts lack model support")
        once = n[support]

        def objective(x):
            mu = a@x+offset
            safe = np.maximum(mu[support],1e-50)
            # Use the saturated-model constant so ftol remains meaningful.
            delta = mu[support]-once
            dev = mu[~support].sum()+np.sum(delta+xlogy(once,once/safe))
            gradient = np.ones_like(mu)
            gradient[support] -= once/safe
            return float(dev), a.T@gradient

        def residual_kkt(x, gradient):
            active = x > 1e-8
            residual = np.where(active,gradient,np.minimum(gradient,0))
            return active, float(np.max(np.abs(residual)))

        guess = (np.full(a.shape[1],1./a.shape[1]) if start is None
                 else np.maximum(np.asarray(start)*self.totals/norm,1e-7))
        answer = minimize(objective,guess,jac=True,method="L-BFGS-B",
                          bounds=[(0,None)]*a.shape[1],
                          options={"ftol":1e-16,"gtol":1e-9,"maxiter":1500,"maxls":80})
        estimate = answer.x
        active, residual = residual_kkt(estimate,answer.jac)
        value = answer.fun
        if residual > 2e-7:
            # The objective can stop changing in floating point before the
            # gradient converges. Polish on the free face with exact Hessian.
            for _ in range(12):
                value,gradient = objective(estimate)
                active,residual = residual_kkt(estimate,gradient)
                if residual <= 2e-7:
                    break
                free = active | (gradient<0)
                design = a[support][:,free]
                mu = np.maximum((a@estimate+offset)[support],1e-40)
                hessian = (design.T*(once/mu**2))@design
                direction = np.zeros_like(estimate)
                direction[free] = np.linalg.lstsq(hessian,-gradient[free],rcond=1e-12)[0]
                step = 1.
                for _ in range(24):
                    trial = np.maximum(estimate+step*direction,0.)
                    proposal,_ = objective(trial)
                    if proposal <= value-1e-4*abs(gradient@(trial-estimate))+2e-16:
                        estimate = trial
                        break
                    step *= .5
                else:
                    break
        value,gradient = objective(estimate)
        active,residual = residual_kkt(estimate,gradient)
        if not np.isfinite(value) or residual>2e-6:
            raise RuntimeError(f"Poisson fit failed stationarity check at {residual:.3g}")
        return Refit(estimate*norm/self.totals,active,residual,2*norm*max(0.,value))
