import numpy as np
import statsmodels.api as sm
from scipy.stats import t

from seismic_ts2.ols import circular_shift_p, ols


def test_ols_vectorized():
    rng = np.random.default_rng(102)
    x = rng.normal(size=(80, 4))
    covariates = rng.normal(size=(80, 3))
    z = 0.2 * x[:, 0] + rng.normal(size=80)
    fit = ols(z, x, influence=True)
    adjusted = ols(z, x, covariates)
    for j in range(x.shape[1]):
        ref = sm.OLS(z, sm.add_constant(x[:, j])).fit()
        np.testing.assert_allclose([fit.beta[j], fit.se[j], fit.t[j], fit.p[j], fit.r2[j]],
                                   [ref.params[1], ref.bse[1], ref.tvalues[1],
                                    t.sf(ref.tvalues[1], ref.df_resid), ref.rsquared], atol=1e-12)
        np.testing.assert_allclose(fit.dfbetas[:, j], ref.get_influence().dfbetas[:, 1], atol=1e-12)
        ref = sm.OLS(z, sm.add_constant(np.column_stack([covariates, x[:, j]]))).fit()
        np.testing.assert_allclose([adjusted.beta[j], adjusted.se[j], adjusted.r2[j]],
                                   [ref.params[-1], ref.bse[-1], ref.rsquared], atol=1e-12)


def test_circular_shift_no_shifts_possible():
    z = np.arange(5.0)
    x = np.column_stack([z * -1, z])
    np.testing.assert_array_equal(circular_shift_p(z, x, np.arange(len(z)), 19, np.random.default_rng(42)),
                                  [1, 1])
