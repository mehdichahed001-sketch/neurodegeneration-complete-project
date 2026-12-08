"""Select the frozen atlas and disease gene universes."""

import pandas as pd


def genes_for_universe(specificity, annotations, trait_ids):
    """Map Ensembl-indexed specificity to Entrez and count each disease overlap."""
    axis = specificity.index
    if axis.has_duplicates or axis.hasnans or annotations["ensembl_id"].duplicated().any():
        raise ValueError("Invalid or duplicate atlas feature identifiers")
    if not axis.isin(annotations["ensembl_id"]).all():
        raise ValueError("Primary specificity has genes missing from atlas annotations")
    selected = annotations.set_index("ensembl_id").loc[axis]
    coding = selected.loc[selected["protein_coding_autosomal"]]
    ids = coding["entrez"].astype("string")
    valid = ids.str.fullmatch(r"[1-9]\d*").fillna(False)
    ambiguous = ids.duplicated(keep=False) & valid
    mapped = coding.loc[valid & ~ambiguous]
    mapped_ids = shared = pd.Index(mapped["entrez"])
    stages = [
        ("atlas_specificity", len(axis), len(axis)),
        ("protein_coding_autosomal", len(axis), len(coding)),
        ("unique_entrez", len(coding), len(mapped)),
    ]
    for trait, ids in trait_ids.items():
        stages.append((f"{trait}_overlap", len(mapped), len(mapped_ids.intersection(ids))))
        shared = shared.intersection(ids, sort=False)
    stages.append(("common_disease_universe", len(mapped), len(shared)))
    universe = mapped.loc[mapped["entrez"].isin(shared)].reset_index()[
        ["ensembl_id", "entrez", "symbol", "chromosome"]
    ]
    scores = specificity.loc[mapped.index].copy()
    scores.index = pd.Index(mapped["entrez"], name="entrez")
    return universe, scores, stages
