"""Numerical fixtures for the frozen enhancement estimators."""
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
import statsmodels.api as sm

from common import adjust
from conditional import calculate_vif
from donor import family, weights
from ld_blocks import deleted_slopes


def test_block_deletion_matches_all_direct_refits():
    rng = np.random.default_rng(51)
    x = rng.normal(size=(37, 3))
    y = rng.normal(size=len(x))
    ids = np.repeat([0, 3, 17, 40], [7, 12, 6, 12])
    occupied, sizes, fit = deleted_slopes(x, y, ids)
    for i, block in enumerate(occupied):
        keep = ids != block
        assert sizes[i] == (~keep).sum()
        direct = [sm.OLS(y[keep], sm.add_constant(column[keep])).fit().params[1] for column in x.T]
        np.testing.assert_allclose(fit[i], direct, atol=1e-10, rtol=0)
    selected, _, subset = deleted_slopes(x, y, ids, selected={3, 40, 50})
    np.testing.assert_array_equal(selected, [3, 40])
    np.testing.assert_allclose(subset, fit[[1, 3]], atol=1e-10, rtol=0)


def test_block_deletion_flags_constant():
    x = np.array([0, 2, 1, 1, 1, 1.])[:, None]
    y = np.arange(len(x), dtype=float)
    _, _, fit = deleted_slopes(x, y, np.array([0, 0, 1, 1, 2, 2]), selected=[0])
    assert np.isnan(fit[0, 0])


def test_paired_donor_fixture():
    counts = np.array([[2, 9, 7], [6, 1, 0]])
    mean = np.array([[[2, 0, 2, 1, 2], [4, 0, 2, 1, 4], [8, 0, 7, 1, 8]],
                     [[1, 0, 1, 1, 3], [1, 0, 1, 1, 5], [0, 0, 0, 0, 0]]])
    n = counts[:, :, None]
    nz = n * (mean > 0)
    nz[0, 0, 0] = 1
    settings = dict(min_cells_per_arm_per_donor=1, min_paired_donors=2, min_target_cells_pooled=1)
    matrix, sd, empty, labels = weights(counts, n * mean, nz, settings)
    ref, ref_sd, ref_empty, ref_labels = weights(counts, n * mean, nz, settings, reference=True)
    np.testing.assert_allclose(matrix, ref, atol=1e-10, rtol=0)
    assert sd.tolist() == ref_sd.tolist() == [4, 4]
    assert empty.tolist() == ref_empty.tolist() == [False, True, False, False, False]
    assert labels.tolist() == ref_labels.tolist() == [True, True]
    first = student_t.cdf(2, 1)
    a = first * .75
    b = (1 - first)
    np.testing.assert_allclose(matrix[0], [a/(a+b), b/(a+b)], atol=1e-10, rtol=0)
    np.testing.assert_array_equal(matrix[1:], [[0, 0], [1, 0], [.5, .5], [0, 1]])


def test_one_sided_family_and_fixed_slots():
    rng = np.random.default_rng(52)
    z = rng.normal(size=53)
    matrix = pd.DataFrame(dict(a=np.arange(len(z)) / len(z), b=np.ones(len(z))))
    metadata = pd.DataFrame(dict(cell_type=["a", "b"], eligible=[True, True]))
    cfg = {"shared": {"unestimable_adjustment_p": 1.0}}
    result = family(matrix, z, metadata, cfg)
    ref = sm.OLS(z, sm.add_constant(matrix.a)).fit()
    p = student_t.sf(ref.tvalues.iloc[-1], ref.df_resid)
    np.testing.assert_allclose(result.loc[0, ["beta", "se", "p"]].to_numpy(dtype=float),
                               [ref.params.iloc[-1], ref.bse.iloc[-1], p], atol=1e-10, rtol=0)
    assert result.loc[0, "q"] == min(1, 2 * result.loc[0, "p"])
    assert np.isnan(result.loc[1, "q"])
    assert result.loc[1, "reason"] == "constant_predictor"


def test_vif_matches_reference_regression():
    rng = np.random.default_rng(13)
    x = rng.normal(size=(31, 3))
    x[:, 0] += x[:, 1]
    vif, reason = calculate_vif(x)
    assert reason is None
    expected = [1 / (1 - sm.OLS(x[:, j], sm.add_constant(np.delete(x, j, axis=1))).fit().rsquared)
                for j in range(x.shape[1])]
    np.testing.assert_allclose(vif, expected, atol=1e-10, rtol=0)
    assert calculate_vif(np.column_stack((x, x[:, 2])))[1] == "rank_deficient_custom_covariates"
    assert calculate_vif(np.column_stack((x, np.ones(len(x)))))[1] == "constant_custom_covariate"


def test_adjustment_keeps_missing_slot():
    p = adjust([.01, .02, np.nan, .80])
    np.testing.assert_allclose(p, [.04, .04, np.nan, 1.0], equal_nan=True)
