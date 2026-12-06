"""Vectorized gene-row block deletions on the frozen primary fits."""
import numpy as np
import pandas as pd
from scipy import sparse

from common import EPS, aligned, baseline, require, tsv


def block_catalog(path):
    blocks = pd.read_csv(path, sep=r"\s+")
    blocks["chr"] = blocks.chr.str.removeprefix("chr").astype(int)
    blocks = blocks.sort_values(["chr", "start", "stop"]).reset_index(drop=True)
    require(set(blocks.chr) == set(range(1, 23)) and blocks.stop.gt(blocks.start).all()
            and (blocks.groupby("chr").stop.shift().fillna(0) <= blocks.start).all(),
            "Invalid EUR LD partition")
    return blocks


def assign(trait, cfg):
    x, scores, saved = aligned(trait, cfg)
    blocks = block_catalog(cfg["ld_block_influence"]["catalog"])
    ref = tsv("ref/NCBI37.3.gene.loc", header=None, dtype={"gene": str, "chr": str},
              names=["gene", "chr", "start", "stop", "strand", "symbol"]).set_index("gene")
    require(ref.index.is_unique, "Duplicate unexpanded gene IDs")
    ref = ref.loc[x.index]
    require(ref.chr.astype(int).eq(scores.CHR).all() and ref.strand.isin(["+", "-"]).all(),
            "Mismatch of MAGMA and gene-location chromosomes or strand")
    pos = np.where(ref.strand.eq("+"), ref.start, ref.stop) - 1
    membership = np.full(len(x), -1, dtype=int)
    for chrom, intervals in blocks.groupby("chr", sort=True):
        genes = np.flatnonzero(scores.CHR.eq(chrom))
        offsets = intervals.start.searchsorted(pos[genes], side="right") - 1
        require((offsets >= 0).all() and (pos[genes] < intervals.stop.to_numpy()[offsets]).all(),
                f"Unassigned TSS on chromosome {chrom}")
        membership[genes] = intervals.index.to_numpy()[offsets]
    require((membership >= 0).all(), "Unassigned TSS")
    intervals = blocks.iloc[membership].reset_index(drop=True)
    boundary = (scores.START.to_numpy() - 1 < intervals.start) | (scores.STOP.to_numpy() > intervals.stop)
    members = pd.DataFrame({"entrez": x.index, "block": membership, "chr": intervals.chr,
                            "start": intervals.start, "stop": intervals.stop, "tss0": pos,
                            "window_crosses_block": boundary})
    return x, scores.ZSTAT.to_numpy(), saved, blocks, members


def deleted_slopes(x, y, membership, selected=None):
    """Subtract group sufficient statistics, then recenter on the retained genes."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xc, yc = x - x.mean(axis=0), y - y.mean()
    occupied, codes, counts = np.unique(membership, return_inverse=True, return_counts=True)
    indicator = sparse.csr_matrix((np.ones(len(x)), (codes, np.arange(len(x)))),
                                  shape=(len(occupied), len(x)))
    if selected is not None:
        take = np.isin(occupied, selected)
        occupied, counts, indicator = occupied[take], counts[take], indicator[take]
    kept = (len(x) - counts)[:, None]
    sx = xc.sum(axis=0) - indicator @ xc
    sy = (yc.sum() - indicator @ yc)[:, None]
    sxx = (xc ** 2).sum(axis=0) - indicator @ (xc ** 2)
    sxy = (xc * yc[:, None]).sum(axis=0) - indicator @ (xc * yc[:, None])
    syy = (yc @ yc - indicator @ (yc * yc))[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        # Detect a constant retained predictor even when subtraction leaves roundoff.
        scale = np.sum(xc ** 2, axis=0)
        var = sxx - sx ** 2 / kept
        cov = sxy - sx * sy / kept
        v_y = syy - sy ** 2 / kept
        good = (kept > 2) & (var > np.finfo(float).eps * scale) & (v_y > 0)
        slope = np.divide(cov, var, out=np.full_like(cov, np.nan), where=good)
    return occupied, counts, slope


def validation(trait, cfg):
    x, y, frozen, _, members = assign(trait, cfg)
    deltas = baseline(x, y, frozen)
    ids = members.set_index("entrez").block
    anchors = {"first_chr1": 0, **{name: int(ids[gene]) for name, gene in (("HTT", "3064"), ("APOE", "348"))
                                   if gene in ids}}
    occupied, _, slopes = deleted_slopes(x, y, ids.to_numpy(), selected=set(anchors.values()))
    checks = {}
    for name, block in anchors.items():
        if block not in occupied:
            checks[name] = {"status": "unoccupied", "block": block}
            continue
        keep = ids.ne(block).to_numpy()
        dx = x.to_numpy()[keep]
        dy = y[keep]
        direct = np.linalg.lstsq(np.column_stack((np.ones(len(dx)), dx[:, 0])), dy, rcond=None)[0][1]
        # Independent centered dot products across all labels plus an explicit intercept refit.
        ref_x, ref_y = dx - dx.mean(0), dy - dy.mean()
        refit = (ref_x.T @ ref_y) / np.einsum("ij,ij->j", ref_x, ref_x)
        expected = slopes[np.flatnonzero(occupied == block)[0]]
        delta = float(np.max(np.abs(expected - refit)))
        require(delta <= EPS and abs(direct - expected[0]) <= EPS,
                f"Block deletion differs from direct refit: {trait}/{name}/{delta}")
        checks[name] = {"status": "passed", "block": block, "labels": len(refit),
                        "genes_retained": int(keep.sum()), "max_beta_delta": delta}
    return {"passed": True, "genes": len(x), "labels": len(x.columns), "baseline_delta": deltas,
            "window_crossing_genes": int(members.window_crosses_block.sum()), "direct_refits": checks}


def influence(trait, cfg):
    x, y, frozen, blocks, members = assign(trait, cfg)
    occupied, counts, slopes = deleted_slopes(x, y, members.block.to_numpy())
    beta, se = frozen.beta.to_numpy(), frozen.se.to_numpy()
    delta = (beta - slopes) / se
    v = blocks.loc[occupied]
    nlabels = len(x.columns)
    block_frame = v.loc[v.index.repeat(nlabels)].reset_index(names="block")
    table = block_frame.assign(
        trait=trait, cell_type=np.tile(x.columns, len(occupied)),
        genes_removed=np.repeat(counts, nlabels), genes_retained=np.repeat(len(x) - counts, nlabels),
        beta_full=np.tile(beta, len(occupied)), se_full=np.tile(se, len(occupied)),
        beta_deleted=slopes.ravel(), standardized_change=delta.ravel())
    table["absolute_change"] = table.standardized_change.abs()
    table["sign_change"] = (np.sign(table.beta_full) * np.sign(table.beta_deleted)).lt(0)
    table["flagged"] = table.absolute_change.ge(cfg["ld_block_influence"]["descriptive_flag_absolute_effect_at_least"])
    table["status"] = np.where(table.beta_deleted.isna(), "unestimable", "estimated")
    table = table.sort_values(["cell_type", "absolute_change", "chr", "start"], ascending=[True, False, True, True])
    rank = table.groupby("cell_type").cumcount() + 1
    table["absolute_rank"] = rank.astype("Int64").where(table.status.eq("estimated"))
    return table, members, {"genes": len(x), "occupied_blocks": len(occupied), "labels": nlabels,
                            "deletions": len(table), "flagged": int(table.flagged.sum()),
                            "unestimable": int(table.beta_deleted.isna().sum())}
