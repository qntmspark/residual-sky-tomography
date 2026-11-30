"""Sparse spherical graphs and noise centering for count residuals."""

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree


def spherical_edges(vectors, maximum_rad):
    pairs = cKDTree(vectors).query_pairs(2 * np.sin(maximum_rad / 2), output_type="ndarray")
    i, j = pairs.T
    separation = 2 * np.arcsin(np.minimum(1, np.linalg.norm(vectors[i] - vectors[j], axis=1) / 2))
    return i, j, separation


def symmetric_adjacency(size, i, j, weights):
    if np.any(i == j) or np.any(weights < 0) or not np.all(np.isfinite(weights)):
        raise ValueError("Graph edges require finite nonnegative weights and distinct vertices")
    return sparse.csr_matrix((np.r_[weights, weights], (np.r_[i, j], np.r_[j, i])),
                             shape=(size, size))


def laplacian(size, i, j, weights, normalize_trace=True):
    adjacency = symmetric_adjacency(size, i, j, weights)
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    if degree.sum() <= 0:
        raise ValueError("Graph has no weighted edges")
    matrix = sparse.diags(degree, format="csr") - adjacency
    return matrix / degree.sum() if normalize_trace else matrix


def pearson_after_refit(counts, null_probabilities):
    """Refit a free total, conditional on the observed event count."""
    if np.any(null_probabilities <= 0) or not np.isclose(np.sum(null_probabilities), 1):
        raise ValueError("A normalized positive null shape is required")
    if np.any(counts < 0):
        raise ValueError("Expected nonnegative counts")
    expectation = counts.sum(axis=-1, keepdims=True) * null_probabilities
    if np.any(expectation == 0):
        raise ValueError("Pearson residual undefined in an empty observation")
    return (counts - expectation) / np.sqrt(expectation)


def energy(residual, operator):
    return np.sum(residual * (operator @ residual.T).T, axis=-1)


def null_energy_trace(operator, null_probabilities):
    """Trace of L times the exact conditional Pearson null covariance."""
    v = np.sqrt(null_probabilities)
    return float(operator.diagonal().sum() - v @ (operator @ v))
