from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control


def test_results_schema():
    path = Path("results/associations.tsv")
    if not path.exists():
        path = Path("results/associations.tsv.gz")
    if not path.exists():
        path = Path("results/core/associations.tsv.gz")
    if not path.exists():
        pytest.skip("Production association table has not been generated")
    data = pd.read_csv(path, sep="\t")
    expected = (
        "trait trait_role accession atlas_release spec_variant analysis label granularity cell_type tissue "
        "n_cells n_donors n_genes beta se t p fdr r2 n_influential top_influential config_sha256 git_commit "
        "inputs_digest utc"
    ).split()
    assert list(data.columns) == expected
    primary = data.loc[data.label.eq("primary")]
    for _, family in primary.groupby("trait"):
        targets = family.loc[family.fdr.lt(.05)]
        if targets.empty:
            targets = family.nsmallest(3, "p")
        assert set(family.dropna(subset=["n_influential"]).cell_type) == set(targets.cell_type)
        for row in targets.itertuples():
            count = int(row.n_influential)
            assert count >= 0
            assert (len(str(row.top_influential).split("|")) if count else 0) == min(5, count)
    assert data.label.isin(["primary", "sensitivity", "diagnostic"]).all()
    assert data.loc[data.label.eq("primary"), "spec_variant"].eq("primary").all()
    assert data.loc[data.label.eq("primary"), "analysis"].eq("primary").all()
    assert not data.duplicated(["trait", "spec_variant", "analysis", "cell_type"]).any()
    assert data.p.between(0, 1).all() and data.fdr.between(0, 1).all()
    assert data.n_genes.gt(2).all()
    for _, family in data.groupby(["trait", "spec_variant", "analysis"]):
        np.testing.assert_allclose(family.fdr, false_discovery_control(family.p), atol=1e-12, rtol=1e-10)
