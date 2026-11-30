"""Bounded sparse graph filters and cross-split diagnostic kernels."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import factorized


def smooth_step(laplacian):
    """I-L/lambda_bound has spectrum in [0,1] for a positive Laplacian."""
    bound=2*laplacian.diagonal().max()
    if bound<=0:
        raise ValueError("Graph requires at least one edge")
    return sparse.eye(laplacian.shape[0],format="csr")-laplacian/bound


def spectral_filters(laplacian, values, steps=(3,12)):
    transition=smooth_step(laplacian)
    slow=values
    for _ in range(steps[0]):
        slow=(transition@slow.T).T
    smoother=slow
    for _ in range(steps[1]-steps[0]):
        smoother=(transition@smoother.T).T
    return smoother, slow-smoother


def graph_ridge(laplacian, values, strength):
    if strength<0:
        raise ValueError("Regularization strength is nonnegative")
    degree=laplacian.diagonal().mean()
    system=sparse.eye(laplacian.shape[0],format="csc")+strength/degree*laplacian.tocsc()
    solve=factorized(system)
    shape=values.shape
    return solve(values.reshape(-1,shape[-1]).T).T.reshape(shape)


def bilinear(left, laplacian, right):
    return np.sum(left*(laplacian@right.T).T,axis=-1)


def gaussian_quadratic_moments(operator, covariance, mean):
    lc=operator@covariance
    transformed=operator@mean
    expectation=np.trace(lc)+mean@transformed
    variance=2*np.einsum("ij,ji->",lc,lc)+4*transformed@covariance@transformed
    return float(expectation),float(variance)
