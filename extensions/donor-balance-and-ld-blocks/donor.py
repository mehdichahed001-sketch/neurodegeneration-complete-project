"""Compute paired equal-donor specificity from the frozen TS2 cube."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import stdtr
from scipy.stats import t as student_t
import yaml
import zarr

from common import adjust, aligned, baseline, load, require, spec, tsv, unique
from seismic_ts2.ols import ols
from seismic_ts2.specificity import specificity


def eligibility(n, config):
    rest = n.sum(axis=0) - n
    paired = (n >= config["min_cells_per_arm_per_donor"]) & (rest >= config["min_cells_per_arm_per_donor"])
    valid = (paired.sum(axis=1) >= config["min_paired_donors"]) & (n.sum(axis=1) >= config["min_target_cells_pooled"])
    return paired, valid


def weights(n, sums, nz, config, reference=False):
    """Both paths consume pooled (label, donor, gene) stats and preserve the group axis."""
    paired, valid = eligibility(n, config)
    donor_total = sums.sum(axis=0)
    donor_n = n.sum(axis=0)
    result = np.zeros((sums.shape[2], n.shape[0]))
    zero_sd = np.zeros(len(n), dtype=int)
    for label in np.flatnonzero(valid):
        take = np.flatnonzero(paired[label])
        if reference:
            d, r = [], []
            for donor in take:
                n_target = n[label, donor]
                n_rest = donor_n[donor] - n_target
                target = sums[label, donor]
                d.append(target / n_target - (donor_total[donor] - target) / n_rest)
                r.append(nz[label, donor] / n_target)
            d, r = np.stack(d), np.stack(r)
        else:
            target_n = n[label, take, None]
            target = sums[label, take]
            d = target / target_n - (donor_total[take] - target) / (donor_n[take, None] - target_n)
            r = nz[label, take] / target_n
        mean = d.mean(axis=0)
        sd = d.std(axis=0, ddof=1)
        nonzero = sd != 0
        zero_sd[label] = np.count_nonzero(~nonzero)
        u = np.where(mean > 0, 1., np.where(mean < 0, 0., .5))
        statistic = mean[nonzero] / (sd[nonzero] / np.sqrt(len(take)))
        if reference:
            u[nonzero] = student_t.cdf(statistic, len(take)-1)
        else:
            u[nonzero] = stdtr(len(take)-1, statistic)
        result[:, label] = u * r.mean(axis=0)
    if reference:
        denominator = np.add.reduce(result, axis=1, keepdims=True)
    else:
        denominator = result.sum(axis=1, keepdims=True)
    balanced = np.divide(result, denominator, out=np.zeros_like(result), where=denominator > 0)
    return balanced, zero_sd, denominator[:, 0] == 0, valid


def family(matrix, z, metadata, cfg):
    x = matrix.to_numpy()
    z = np.asarray(z)
    valid = metadata.eligible.to_numpy() & (np.ptp(x, axis=0) > 0)
    valid &= len(z) > 2 and np.isfinite(z).all() and np.ptp(z) > 0
    centered = x[:, valid] - x[:, valid].mean(axis=0)
    yc = z - z.mean()
    b = (centered.T @ yc) / np.square(centered).sum(axis=0)
    sse = np.square(yc[:, None] - centered * b).sum(axis=0)
    valid[np.flatnonzero(valid)] = np.isfinite(sse) & (sse > 0)
    values = {name: np.full(x.shape[1], np.nan) for name in ("beta", "se", "t", "p", "r2")}
    if valid.any():
        fit = ols(z, x[:, valid])
        for field in values:
            values[field][valid] = getattr(fit, field)
    reason = np.where(~metadata.eligible, "ineligible_label", np.where(np.ptp(x, axis=0) == 0,
                                                                      "constant_predictor", "undefined_fit"))
    return metadata.assign(n_genes=len(z), **values, q=adjust(values["p"], cfg["shared"]["unestimable_adjustment_p"]),
                           status=np.where(valid, "estimated", "unestimable"), reason=np.where(valid, "", reason),
                           family_slots=x.shape[1])


def cube_check(cfg, out):
    c = cfg["donor_balanced_seismic"]
    root = Path(c["input_cube"])
    cube = zarr.open_group(root, mode="r")
    all_groups = pd.read_parquet(root / "groups.parquet")
    all_genes = pd.read_parquet(root / "genes.parquet").ensembl_id
    config = yaml.safe_load(Path("config/analysis.yaml").read_text())
    names = tsv("data/spec/primary.groups.tsv")
    labels = pd.Index(names.group, name="cell_type")
    donors = pd.Index(sorted(all_groups.donor.unique()))
    groups = all_groups.loc[all_groups.cell_type.isin(labels) & all_groups.assay.isin(config["atlas"]["droplet_assays"])]
    g, d = labels.get_indexer(groups.cell_type), donors.get_indexer(groups.donor)
    aggregate = sparse.csr_matrix((np.ones(len(groups)), (g * len(donors) + d, np.arange(len(groups)))),
                                  shape=(len(labels) * len(donors), len(groups)))
    pool = sparse.csr_matrix((np.ones(len(groups)), (g, np.arange(len(groups)))),
                             shape=(len(labels), len(groups)))
    n = (aggregate @ groups.n.to_numpy()).reshape(len(labels), len(donors))
    require(np.array_equal(n.sum(axis=1), names.n_cells) and np.array_equal((n > 0).sum(axis=1), names.n_donors),
            "Primary cube group support changed")
    paired, valid = eligibility(n, c)
    rest = n.sum(axis=0) - n
    metadata = pd.DataFrame({"cell_type": labels, "n_paired_donors": paired.sum(axis=1), "eligible": valid,
                             "small_donor_count": paired.sum(axis=1) == c["min_paired_donors"],
                             "target_cells_all": n.sum(axis=1), "target_cells_paired": (n * paired).sum(axis=1),
                             "rest_cells_paired": (rest * paired).sum(axis=1)})
    i, j = np.where(paired)
    pairs = pd.DataFrame({"cell_type": labels[i], "donor": donors[j], "target_cells": n[i, j], "rest_cells": rest[i, j]})
    mapped = pd.read_parquet("data/stats/qc/gene_attrition_mapped.parquet")
    eligible = mapped.loc[mapped.variant.eq("primary"), "entrez"].astype(str)
    ids = tsv("data/gwas-extension/atlas/full_map.tsv", dtype=str)
    require(eligible.is_unique and ids.entrez.is_unique, "Ambiguous atlas Entrez mapping")
    mapped = unique(ids.loc[ids.entrez.isin(eligible)], ["ensembl_id"])
    require(mapped.entrez.is_unique and len(mapped) == 15095, "Primary mapped gene axis changed")
    frozen = spec("data/spec/primary.entrez.tsv")
    require(frozen.columns.equals(labels) and set(mapped.entrez) == set(frozen.index), "Mapped or label axes changed")
    qa = config["atlas"]["qc"]
    cell_blocks, donor_blocks = [], []
    zeros, empty = np.zeros(len(labels), dtype=int), 0
    ref_delta = 0.
    chunk_size = cube["S1"].chunks[1]
    used = groups.index.to_numpy()
    for begin in range(0, len(all_genes), chunk_size):
        chunk = slice(begin, begin + chunk_size)
        ids = all_genes.iloc[chunk]
        col = ids.isin(mapped.index).to_numpy()
        s1, s2, nz = (cube[key].oindex[used, chunk] for key in ("S1", "S2", "NZ"))
        cell, keep, _ = specificity(n.sum(axis=1), pool @ s1, pool @ s2, pool @ nz,
                                    qa["gene_min_cells"], qa["gene_min_mean_log"])
        require(not np.any(col & ~keep), "A frozen mapped gene failed the cell-weighted expression filters")
        idx = pd.Index(mapped.loc[ids[col], "entrez"], name="entrez")
        cell_blocks.append(pd.DataFrame(cell[col[keep]], index=idx, columns=labels))
        if len(idx) == 0:
            continue
        shape = (*n.shape, len(idx))
        stats = (n, (aggregate @ s1[:, col]).reshape(shape), (aggregate @ nz[:, col]).reshape(shape), c)
        balanced, z_sd, z_rows, got = weights(*stats)
        reference, expected_sd, expected_rows, ref_valid = weights(*stats, reference=True)
        require(np.array_equal(z_sd, expected_sd) and np.array_equal(z_rows, expected_rows)
                and np.array_equal(got, ref_valid) and np.array_equal(got, valid), "Donor reference masks differ")
        ref_delta = max(ref_delta, float(np.max(np.abs(balanced - reference))))
        donor_blocks.append(pd.DataFrame(balanced, index=idx, columns=labels))
        zeros += z_sd
        empty += z_rows.sum()
    cell = pd.concat(cell_blocks).loc[frozen.index]
    donor = pd.concat(donor_blocks).loc[frozen.index]
    require(np.isfinite(cell).all().all() and np.isfinite(donor).all().all(), "Nonfinite atlas specificity")
    cell_delta = float(np.max(np.abs(cell - frozen).to_numpy()))
    require(cell_delta <= c["reference_max_abs_delta"] and ref_delta <= c["reference_max_abs_delta"],
            f"Specificity equivalence failed: cell={cell_delta:g}, donor={ref_delta:g}")
    fit_checks = {}
    for trait in cfg["endpoints"]:
        x, scores, a = aligned(trait, cfg)
        fit_checks[trait] = baseline(cell.loc[x.index], scores.ZSTAT.to_numpy(), a)
    metadata["genes_zero_donor_sd"] = zeros
    donor.to_parquet(out.matrix)
    metadata.to_csv(out.groups, sep="\t", index=False)
    pairs.to_csv(out.pairs, sep="\t", index=False)
    return {"passed": True, "cube_genes": len(all_genes), "genes": len(donor), "groups": len(labels),
            "eligible_labels": int(valid.sum()), "donors": len(donors), "cells": int(n.sum()), "donor_pairs": len(pairs),
            "genes_zero_normalizer": int(empty), "max_cell_weighted_delta": cell_delta, "max_donor_delta": ref_delta,
            "cell_weighted_ols_deltas": fit_checks}


def controls(matrix, metadata, cfg):
    records, tests = [], []
    g2 = load("results/qc/g2_controls.json")
    for trait, target in cfg["donor_balanced_seismic"]["control_families"].items():
        data = unique(tsv(f"data/magma/{trait}.z.tsv", dtype={"entrez": str}), ["entrez"])
        genes = matrix.index.intersection(data.index, sort=False)
        saved = next(ctrl for ctrl in g2["controls"] if ctrl["trait"] == trait)
        require(len(genes) == saved["genes"]["shared"]
                and 1 - len(genes)/len(matrix) <= cfg["shared"]["max_technical_gene_loss"], "Control gene overlap changed")
        table = family(matrix.loc[genes], data.loc[genes, "z"], metadata, cfg).assign(trait=trait)
        lead = table.loc[table.cell_type.eq(target)].iloc[0]
        records.append({"trait": trait, "target": target, "genes": len(genes), "family_slots": len(table),
                        "beta": float(lead.beta) if np.isfinite(lead.beta) else None,
                        "p": float(lead.p) if np.isfinite(lead.p) else None,
                        "q": float(lead.q) if np.isfinite(lead.q) else None,
                        "donors": int(lead.n_paired_donors),
                        "passed": bool(lead.beta > 0 and lead.q < cfg["shared"]["alpha"])})
        tests.append(table)
    return pd.concat(tests, ignore_index=True), {"passed": all(row["passed"] for row in records),
                                                  "tests": sum(map(len, tests)), "controls": records}
