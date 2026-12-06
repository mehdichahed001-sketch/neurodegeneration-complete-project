"""Compute seismic specificity using retained cell-group sufficient statistics."""

import numpy as np
from scipy.special import log_ndtr, ndtr


def normal_cdf(z):
    z = np.asarray(z, dtype=np.float64)
    probability = np.empty_like(z)
    ndtr(z, out=probability)
    tail = (probability == 0) & np.isfinite(z)
    # ndtr can round to zero before the float64 subnormal range ends.
    with np.errstate(under="ignore"):
        probability[tail] = np.exp(log_ndtr(z[tail]))
    return probability


def specificity(n, s1, s2, nz, min_cells_gene_exp=10, min_avg_exp_ct=0.01):
    if len(n) < 2 or np.any(n < 2):
        raise ValueError("Specificity requires two or more groups of at least two cells")
    n = n[:, None]
    mean = s1 / n
    detected = nz.sum(axis=0) >= min_cells_gene_exp
    keep = detected & (mean.mean(axis=0) >= min_avg_exp_ct)
    mean, s1, s2, nz = (array[:, keep] for array in (mean, s1, s2, nz))
    out = np.ones((len(n), len(n))) - np.eye(len(n))
    out_n = out @ n
    out_mean = (out @ s1) / out_n
    # The pinned package divides sample variance by n - 1 again.
    variance = (s2 - 2 * mean * s1 + (mean ** 2) * n) / (n - 1)
    out_variance = (out @ (variance * (n - 1)) + out @ ((mean ** 2) * n)
                    - (out_mean ** 2) * out_n) / (out_n - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        score = normal_cdf((mean - out_mean) / np.sqrt(variance / (n - 1) + out_variance / (out_n - 1)))
        score *= nz / n
        score /= score.sum(axis=0)
    return score.T, keep, int(detected.sum())
