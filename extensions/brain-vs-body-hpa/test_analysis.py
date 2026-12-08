"""Numerical and control-gating checks for the frozen implementation."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import t
import statsmodels.api as sm

from analysis import bh, control_ols, fit, properties


def test_properties():
    e = np.array([[0, 0, 3, 1], [0, 0, 0, 0], [1.1, 1.1, 1.1, 1.1]])
    mean, centered, ranks = properties(e)
    np.testing.assert_allclose(mean, [1, 0, 1.1])
    np.testing.assert_allclose(centered, [[-1, -1, 2, 0], [0]*4, [0]*4])
    np.testing.assert_allclose(ranks, [[-1/3, -1/3, 1/2, 1/6], [0]*4, [0]*4])
    for result in (centered, ranks):
        np.testing.assert_allclose(result.sum(axis=1), 0, atol=1e-10)


def test_control_ols():
    rng = np.random.default_rng(20261205)
    mean, noise, x = rng.normal(size=(3, 120))
    predictors = np.column_stack((x+mean, noise, np.zeros(len(x)), mean))
    z = 0.3*x + 0.5*mean + rng.normal(size=len(x))
    result = control_ols(predictors, mean, z)
    for pos in (0, 1):
        ref = sm.OLS(z, sm.add_constant(np.column_stack((mean, predictors[:, pos])))).fit()
        expected = [ref.params[-1], ref.bse[-1], ref.tvalues[-1], t.sf(ref.tvalues[-1], ref.df_resid)]
        np.testing.assert_allclose(result.iloc[pos], expected, atol=1e-13, rtol=1e-11)
    assert result.iloc[2:].isna().all().all()


def test_bh_counts_missing_slots():
    np.testing.assert_allclose(bh([0.01, np.nan, 0.03, 0.5]), [0.04, np.nan, 0.06, 2/3])


def test_failed_gate_holds_all_slots_without_reading_properties(tmp_path):
    labels = tmp_path / "labels.tsv"
    gate = tmp_path / "gate.json"
    pd.DataFrame({"cell_type": ["a", "b"], "VARIABLE": ["ct_001", "ct_002"]}).to_csv(labels, sep="\t", index=False)
    gate.write_text('{"passed": false}')
    cfg = {"universe": {"size": 14746}, "atlases": {"atlas": {"labels": 2}}}
    result, qc = fit("endpoint", "atlas", "primary", SimpleNamespace(labels=labels, gates=[gate]), cfg)
    assert result.status.eq("held_gate").all()
    assert result[["n_genes", "beta", "p", "q"]].isna().all().all()
    assert not qc["passed"] and qc["tested"] == 0
