"""Poisson component fits, local foreground projection and detector-space divergence."""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import svd
from scipy.optimize import minimize
from scipy.special import xlogy


@dataclass
class ComponentsFit:
    scale: np.ndarray
    mean: np.ndarray
    negative_log_likelihood: float
    information: np.ndarray
    conditional_covariance: np.ndarray
    rank: int
    active: np.ndarray
    kkt_error: float


def poisson_nll(counts, mean):
    n, mu = np.broadcast_arrays(counts,mean)
    if np.any(n<0) or np.any(mu<0) or np.any((mu==0)&(n>0)):
        return np.inf
    return float(np.sum(mu-xlogy(n,mu)))


def fit_components(counts, templates, fixed=None):
    """Minimize the independent count likelihood for nonnegative component scales.

    Templates are columns with units of counts at nominal amplitude one. A
    fixed mean can carry shared sources or one component in a profile scan.
    """
    n = np.asarray(counts,dtype=float).reshape(-1)
    a = np.asarray(templates,dtype=float).reshape(len(n),-1)
    fixed = np.zeros_like(n) if fixed is None else np.asarray(fixed,dtype=float).reshape(-1)
    if fixed.shape!=n.shape or np.any(n<0) or np.any(n!=np.floor(n)):
        raise ValueError("Counts must be nonnegative integers on the model grid")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(fixed))) or np.any(a<0) or np.any(fixed<0):
        raise ValueError("Expected finite, nonnegative component templates")
    totals = a.sum(axis=0)
    if np.any(totals<=0) or np.any((a.sum(axis=1)+fixed==0)&(n>0)):
        raise ValueError("Component columns and observed bins require model support")
    count_scale = max(float(n.sum()),1.)
    a_norm = a/totals
    f, data = fixed/count_scale,n/count_scale

    def objective(fractions):
        mean = np.maximum(a_norm@fractions+f,1e-50)
        # Divide by total counts and omit the saturated-model constant.
        return np.sum(mean-xlogy(data,mean)), a_norm.T@(1-data/mean)

    guess=np.full(a.shape[1],max(0.1,(n.sum()-fixed.sum())/count_scale)/a.shape[1])
    result=minimize(objective,guess,jac=True,method="L-BFGS-B",bounds=[(0,None)]*a.shape[1],
                    options={"ftol":1e-15,"gtol":5e-9,"maxiter":1200,"maxls":80})
    active = result.x>1e-8
    projected = np.where(active,result.jac,np.minimum(result.jac,0))
    kkt = float(np.max(np.abs(projected)))
    if not result.success or kkt>2e-6:
        raise RuntimeError(f"Poisson component optimizer failed ({result.message}, KKT {kkt:.3g})")
    scale = result.x*count_scale/totals
    mean = a@scale+fixed
    weighted=a/np.sqrt(np.maximum(mean,1e-50))[:,None]
    information=weighted.T@weighted
    covariance=np.zeros_like(information)
    information_active=information[np.ix_(active,active)]
    rank=int(np.linalg.matrix_rank(information_active,hermitian=True)) if any(active) else 0
    if any(active):
        covariance[np.ix_(active,active)] = np.linalg.pinv(information_active,hermitian=True,rcond=1e-10)
    return ComponentsFit(scale,mean,poisson_nll(n,mean),information,covariance,rank,active,kkt)


def nuisance_basis(derivatives, rtol=1e-10):
    """Column-space basis of whitened nuisance derivatives, including rank loss."""
    x=np.asarray(derivatives,dtype=float)
    norms=np.linalg.norm(x,axis=0)
    informative=norms>0
    if not any(informative):
        return np.zeros((len(x),0))
    u,s,_=svd(x[:,informative]/norms[informative],full_matrices=False)
    return u[:,s>rtol*s[0]]


def perpendicular(values, basis):
    values=np.asarray(values,dtype=float)
    return values-(values@basis)@basis.T


def poisson_kl(first, second):
    a,b=np.broadcast_arrays(first,second)
    if np.any(a<0) or np.any(b<0):
        raise ValueError("Poisson means must be nonnegative")
    if np.any((b==0)&(a>0)):
        return np.inf
    good=a>0
    return float(np.sum(b-a)+np.sum(xlogy(a[good],a[good]/b[good])))
