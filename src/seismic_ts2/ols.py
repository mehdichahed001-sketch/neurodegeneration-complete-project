"""Vectorized one-sided models and influence for seismic robustness checks."""

from dataclasses import dataclass

import numpy as np
from scipy.stats import t as student_t


@dataclass
class Fits:
    beta: np.ndarray
    se: np.ndarray
    t: np.ndarray
    p: np.ndarray
    r2: np.ndarray
    dfbetas: np.ndarray | None = None


def ols(z, specificity, covariates=None, influence=False):
    """Fit each specificity column, optionally after residualizing nuisance terms."""
    z = np.asarray(z, dtype=np.float64)
    x = np.asarray(specificity, dtype=np.float64)
    n = len(z)
    y = z - z.mean()
    total = y @ y
    xc = x - x.mean(axis=0)
    df = n - 2
    if covariates is not None:
        if influence:
            raise ValueError("Influence is implemented for the single-predictor model")
        design = np.column_stack((np.ones(n), covariates))
        q, r = np.linalg.qr(design)
        if np.linalg.matrix_rank(r) != design.shape[1]:
            raise ValueError("Covariate design is rank-deficient")
        xc -= q @ (q.T @ xc)
        y -= q @ (q.T @ y)
        df = n - design.shape[1] - 1
    sxx = (xc ** 2).sum(axis=0)
    if df < 1 or total <= 0 or (sxx <= 0).any():
        raise ValueError("Model is singular or has inadequate data")
    beta = (xc.T @ y) / sxx
    error = y[:, None] - xc * beta
    sse = (error ** 2).sum(axis=0)
    se = np.sqrt(sse / df / sxx)
    t = beta / se
    r2 = 1 - sse / total
    dfbetas = None
    if influence:
        complement = 1 - (1 / n + xc ** 2 / sxx)
        deleted_sd = np.sqrt((sse - error ** 2 / complement) / (n - 3))
        dfbetas = xc * error / (complement * deleted_sd * np.sqrt(sxx))
    result = Fits(beta, se, t, student_t.sf(t, df), r2, dfbetas)
    if not all(np.isfinite(value).all() for value in vars(result).values() if value is not None):
        raise ValueError("Model produced nonfinite statistics")
    return result


def circular_shift_p(z, x, chromosomes, n_perm, rng):
    """One-sided, chromosome-preserving empirical p-values on position-sorted genes."""
    centered = np.asarray(x) - np.asarray(x).mean(axis=0)
    z = np.asarray(z) - np.mean(z)
    observed = centered.T @ z
    blocks = [np.flatnonzero(chromosomes == chrom) for chrom in np.unique(chromosomes)]
    totals = np.zeros(centered.shape[1], dtype=np.int64)
    for start in range(0, n_perm, 32):
        size = min(32, n_perm - start)
        shifted = np.empty((size, len(z)))
        for block in blocks:
            offsets = rng.integers(len(block), size=(size, 1))
            shifted[:, block] = z[block[(np.arange(len(block)) - offsets) % len(block)]]
        values = shifted @ centered
        tied = np.isclose(values, observed, rtol=1e-12, atol=1e-12)
        totals += ((values >= observed) | tied).sum(axis=0)
    return (1 + totals) / (1 + n_perm)
