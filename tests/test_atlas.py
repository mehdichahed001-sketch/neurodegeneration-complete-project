import shutil
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse
from scipy.io import mmwrite
from scipy.special import ndtr

from seismic_ts2.gates import compare
from seismic_ts2.io import GROUP_COLUMNS, atlas_metadata, count_matrix, count_rows
from seismic_ts2.specificity import normal_cdf, specificity
from seismic_ts2.stats_cube import add_chunk, library_sizes, new_stats, tissue_stats


def test_stats_additivity():
    rng = np.random.default_rng(523)
    data = sparse.random(140, 81, density=.18, format="csr", random_state=rng)
    groups = rng.integers(0, 9, size=data.shape[0])
    whole, parts = new_stats(9, data.shape[1]), new_stats(9, data.shape[1])
    add_chunk(whole, data, groups)
    for rows in np.array_split(np.arange(data.shape[0]), 7):
        add_chunk(parts, data[rows], groups[rows])
    for total, summed in zip(whole, parts):
        np.testing.assert_allclose(total, summed, rtol=1e-14, atol=1e-14)


def test_specificity_toy():
    # Gene 2 passes the unweighted expression filter after using unequal group sizes.
    x = sparse.csr_matrix([[1, .035, .25], [3, .035, 0], [0, 0, 0], [2, 0, 0], [4, 0, 0],
                           [1, 0, 0], [2, 0, 0], [3, 0, 0]])
    groups = np.repeat([0, 1], [2, 6])
    totals = new_stats(2, 3)
    add_chunk(totals, x, groups)
    actual, keep, detected = specificity(*totals, min_cells_gene_exp=2)
    expected = []
    for own in (0, 1):
        a, b = x[groups == own].toarray(), x[groups != own].toarray()
        with np.errstate(divide="ignore"):
            z = (a.mean(axis=0) - b.mean(axis=0)) / np.sqrt(a.var(axis=0, ddof=1) / (len(a) - 1)
                                                           + b.var(axis=0, ddof=1) / (len(b) - 1))
        expected.append(ndtr(z) * (a > 0).mean(axis=0))
    expected = np.array(expected).T
    np.testing.assert_array_equal(keep, [True, True, False])
    assert detected == 2
    np.testing.assert_allclose(actual, (expected / expected.sum(axis=1)[:, None])[:2])


def test_normal_cdf_preserves_extreme_tail_and_true_zeros():
    z = np.array([-np.inf, -38.5, -38.4, -38, -37.7, -37.5, 0, np.inf, np.nan])
    result = normal_cdf(z)
    assert result.dtype == np.float64
    np.testing.assert_array_equal(result[:3], [0, 0, 6.4e-323])
    # Compare at the scale of a float64 subnormal rather than a default absolute tolerance.
    spacing = np.nextafter(0.0, 1.0)
    expected_tail = np.array([2.8854283510039645e-316, 2.4834853102776410e-311])
    np.testing.assert_allclose(result[3:5] / spacing, expected_tail / spacing, rtol=0, atol=1)
    np.testing.assert_array_equal(result[5:], ndtr(z[5:]))


def test_specificity_tail_survives_normalization_and_serialization(tmp_path):
    counts = sparse.csr_matrix([[1, 0, 1], [3, 0, 3], [77, 1, 99], [79, 3, 101]], dtype=float)
    stats = new_stats(2, 3)
    add_chunk(stats, counts, np.array([0, 0, 1, 1]))
    scores, keep, _ = specificity(*stats, min_cells_gene_exp=2)
    assert keep.all()
    assert scores[0, 0] == normal_cdf(np.array([-38.0]))[0]
    np.testing.assert_array_equal(scores[1:, 0], [0, 0])
    np.testing.assert_array_equal(scores.sum(axis=1), np.ones(3))
    frame = pd.DataFrame(scores, columns=["a", "b"])
    frame.to_parquet(tmp_path / "streaming.parquet")
    frame.to_csv(tmp_path / "reference.tsv", sep="\t")
    np.testing.assert_array_equal(pd.read_parquet(tmp_path / "streaming.parquet"), scores)
    reference = pd.read_csv(tmp_path / "reference.tsv", sep="\t", index_col=0, float_precision="round_trip")
    np.testing.assert_array_equal(reference, scores)


def test_backed_csr_row_selection_preserves_rows_and_counts(tmp_path):
    # Store two long runs with selected rows before and after an excluded span.
    values = np.arange(120).reshape(40, 3)
    counts = sparse.csr_matrix(values)
    path = tmp_path / "counts.h5ad"
    AnnData(counts, layers={"counts": counts}).write_h5ad(path)

    with h5py.File(path) as handle:
        matrix = count_matrix(handle, "counts")
        for rows in (np.arange(1, 39), np.r_[1:18, 22:39], np.array([39, 1, 1]), np.array([-1, 2]),
                     np.array([], dtype=int)):
            actual = count_rows(matrix, rows)
            assert sparse.isspmatrix_csr(actual)
            assert actual.dtype == np.float64
            np.testing.assert_array_equal(actual.toarray(), values[rows])


@pytest.mark.parametrize("invalid_count", [-1, 0.5, np.nan, np.inf])
def test_backed_counts_reject_invalid_values(tmp_path, invalid_count):
    counts = sparse.csr_matrix([[1], [invalid_count]])
    path = tmp_path / "counts.h5ad"
    AnnData(counts, layers={"counts": counts}).write_h5ad(path)

    with h5py.File(path) as handle:
        matrix = count_matrix(handle, "counts")
        np.testing.assert_array_equal(count_rows(matrix, np.array([0])).data, [1])
        with pytest.raises(ValueError, match="Corrected counts"):
            count_rows(matrix, np.array([0, 1]))


def test_two_pass_atlas(tmp_path):
    cfg = {"cols": {name: name for name in [*GROUP_COLUMNS, "gene_symbol", "ensembl_id"]},
           "counts_layer": "decontXcounts", "chunk_cells": 2, "droplet_assays": ["10x"],
           "qc": {"max_pct_mito": 10}}
    counts = sparse.csr_matrix([[1, 19], [9, 1], [0, 0], [0, 3], [0, 10], [0, 40]], dtype=np.int32)
    cells = pd.DataFrame({"assay": ["10x"] * 3 + ["Smartseq"] + ["10x"] * 2,
                          "cell_type": ["a"] * 5 + ["b"],
                          "tissue": "Ear", "donor": "one", "sex": "female"},
                         index=[f"cell{i}" for i in range(6)])
    var = pd.DataFrame({"gene_symbol": ["MT-A", "B"], "ensembl_id": ["G1.1", "G2.2"]},
                       index=["gene1", "gene2"])
    ad = AnnData(counts, obs=cells, var=var, layers={"decontXcounts": counts})
    path = tmp_path / "tissue.h5ad"
    ad.write_h5ad(path)
    with h5py.File(path) as handle:
        _, groups, genes = atlas_metadata(handle, cfg)
        sizes, qc = library_sizes(handle, groups, genes, cfg)
        assert qc == dict(input=6, droplet=5, eligible=3, other_assay=1, zero_library=1, high_mito=1)
        assert sizes.loc[sizes.eligible, "total"].tolist() == [20, 10, 40]
        target = sizes.loc[sizes.eligible, "total"].median()
        group_meta, (n, s1, s2, nz), sample = tissue_stats(handle, groups, cfg, sizes, target, np.array([0, 5]))
    expected = np.log2(1 + counts[[0, 4, 5]].toarray() * np.array([[1], [2], [.5]]))
    assert group_meta.cell_type.tolist() == ["a", "b"]
    np.testing.assert_array_equal(n, [2, 1])
    np.testing.assert_array_equal(sample.toarray(), counts[[0, 5]].toarray())
    np.testing.assert_allclose(s1, [expected[:2].sum(0), expected[2]])
    np.testing.assert_allclose(s2, [(expected[:2] ** 2).sum(0), expected[2] ** 2])
    np.testing.assert_array_equal(nz, [(expected[:2] > 0).sum(0), expected[2] > 0])


def test_specificity_equivalence(tmp_path):
    rscript = shutil.which("Rscript")
    if not rscript:
        pytest.skip("R package environment needed")
    rng = np.random.default_rng(456)
    x = rng.poisson(rng.uniform(.1, 7, (3, 55))[np.repeat(np.arange(3), [24, 28, 32])]).astype(float)
    x[:, 0] = 1
    x[:, 1] = 0
    x[:, 2] = 0
    x[-1, 2] = 2
    x = sparse.csr_matrix(np.log2(1 + x))
    codes = np.repeat(np.arange(3), [24, 28, 32])
    groups = ["a", "b", "c"]
    genes = np.array([f"gene_{i}" for i in range(x.shape[1])])
    stats = new_stats(3, len(genes))
    add_chunk(stats, x, codes)
    result, keep, _ = specificity(*stats)
    candidate = pd.DataFrame(result, index=genes[keep], columns=groups)
    mmwrite(tmp_path / "gene.mtx", x.T, precision=17)
    (tmp_path / "genes.txt").write_text("\n".join(genes))
    (tmp_path / "labels.txt").write_text("\n".join(np.array(groups)[codes]))
    runner = Path(__file__).parent / "testthat/g1-fixture.R"
    subprocess.run([rscript, "--vanilla", str(runner), str(tmp_path)], check=True)
    reference = pd.read_csv(tmp_path / "reference.tsv", sep="\t", index_col=0)
    gate = compare(reference, candidate)
    assert gate["passed"], gate
    assert gate["max_abs_delta"] < 1e-8
    assert candidate.loc["gene_0"].isna().all()
    assert not compare(reference, candidate.iloc[::-1])["passed"]
    candidate.iloc[1, 0] += 1e-6
    assert not compare(reference, candidate)["passed"]
