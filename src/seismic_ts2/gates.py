"""G1 comparison of named specificity matrices."""

import numpy as np
from scipy.stats import spearmanr


def compare(reference, candidate):
    axes_match = reference.index.equals(candidate.index) and reference.columns.equals(candidate.columns)
    result = {"axes_match": axes_match, "passed": False}
    if not axes_match:
        return result
    left, right = reference.to_numpy(), candidate.to_numpy()
    finite = np.isfinite(left) & np.isfinite(right)
    masks_match = all(np.array_equal(check(left), check(right))
                      for check in (np.isnan, np.isposinf, np.isneginf))
    diff = float(np.max(np.abs(left[finite] - right[finite]))) if finite.any() else None
    correlations = {}
    for i, label in enumerate(reference.columns):
        use = finite[:, i]
        x, y = left[use, i], right[use, i]
        correlation = spearmanr(x, y).statistic if len(np.unique(x)) > 1 and len(np.unique(y)) > 1 else np.nan
        correlations[str(label)] = float(correlation) if np.isfinite(correlation) else None
    max_diff_ok = diff is not None and diff < 1e-8
    ranks_ok = all(r is not None and r > .9999 for r in correlations.values())
    result.update(masks_match=masks_match, max_abs_delta=diff, compared_values=int(finite.sum()),
                  spearman=correlations, passed=bool(masks_match and max_diff_ok and ranks_ok))
    return result
