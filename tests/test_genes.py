import pandas as pd

from seismic_ts2.genes import genes_for_universe


def test_gene_map_keeps_unique_eligible_ids_and_intersects_all_traits():
    annotations = pd.DataFrame({
        "ensembl_id": ["a.1", "b.1", "c.1", "d.1", "e.1", "f.1", "g.1"],
        "entrez": ["1", "2", "3", "3", None, "5", "6"],
        "symbol": list("ABCDEFG"),
        "chromosome": ["chr1"] * 6 + ["chrX"],
        "protein_coding_autosomal": [True, True, True, True, True, False, False],
    })
    scores = pd.DataFrame({"group": range(7)}, index=annotations["ensembl_id"])
    universe, mapped, stages = genes_for_universe(scores, annotations, {
        "AD": pd.Index(["1", "2"]), "PD": pd.Index(["2"]), "ALS": pd.Index(["1", "2"]),
    })
    assert mapped.index.tolist() == ["1", "2"]
    assert mapped["group"].tolist() == [0, 1]
    assert universe["entrez"].tolist() == ["2"]
    assert stages[-1] == ("common_disease_universe", 2, 1)
    assert stages[2] == ("unique_entrez", 5, 2)
