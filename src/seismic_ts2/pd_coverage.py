"""Audit PD reference coverage without changing the MAGMA input."""

import re
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

AUTOSOMES = {str(i): i for i in range(1, 23)}
BASE = {"A": 1, "C": 2, "G": 4, "T": 8}
COMPLEMENT = np.array([int(f"{i:04b}"[::-1], 2) for i in range(16)])
RSID = re.compile(r"rs([1-9][0-9]{0,17})\Z")
BED = ["chrom", "start", "end", "query", "score", "strand"]


def panel_records(path):
    def rows():
        with Path(path).open() as handle:
            for line in handle:
                chrom, rsid, _, pos, a, b = line.split()
                match = RSID.fullmatch(rsid)
                locus = (AUTOSOMES.get(chrom, 0) << 32) | int(pos)
                pair = BASE.get(a, 0) | BASE.get(b, 0) if a != b and a in BASE and b in BASE else 0
                yield (int(match[1]) if match else 0, locus, pair)

    return np.fromiter(rows(), dtype=[("rsid", "i8"), ("locus", "u8"), ("pair", "u1")])


def bounds(sorted_values, queries):
    return (np.searchsorted(sorted_values, queries, side="left"),
            np.searchsorted(sorted_values, queries, side="right"))


def accepted_synonyms(path, query, panel_ids, panel_order, match, exact_present):
    """Accept unique reference rows and reject collisions with earlier matches."""
    sought = query[~exact_present]
    query_rows = np.flatnonzero(~exact_present)
    counts = Counter()
    candidates = {}
    seen = set()
    with Path(path).open() as handle:
        if handle.readline().strip() != "# PREFIX = rs":
            raise ValueError("Unexpected MAGMA synonym prefix")
        for line in handle:
            if line.startswith("#"):
                continue
            group = np.fromstring(line, dtype="i8", sep=" ")
            lo, hi = bounds(sought, group)
            rows = query_rows[lo[hi > lo]]
            if not len(rows):
                continue
            lo, hi = bounds(panel_ids, group)
            n_targets = int((hi - lo).sum())
            if n_targets == 0:
                continue
            for row in rows.tolist():
                if row in seen:
                    candidates[row] = -1
                elif n_targets == 1:
                    candidates[row] = int(panel_order[lo[hi > lo][0]])
                else:
                    candidates[row] = -1
                seen.add(row)
    used = np.zeros(int(panel_order.max()) + 1, dtype=bool)
    used[match[match >= 0]] = True
    claim_count = Counter(target for target in candidates.values() if target >= 0)
    for row, target in candidates.items():
        if target < 0:
            counts["ambiguous_reference"] += 1
        elif used[target]:
            counts["target_already_claimed"] += 1
        elif claim_count[target] != 1:
            counts["query_collision"] += 1
        else:
            match[row] = target
            counts["accepted"] += 1
    alias_present = np.zeros(len(query), dtype=bool)
    alias_present[list(seen)] = True
    counts["with_reference_candidate"] = len(seen)
    return alias_present, counts


def source_snvs(path, query, selected, bed_path, report):
    needed = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "rsid"]
    seen = np.zeros(len(query), dtype=bool)
    pair = np.zeros(len(query), dtype=np.uint8)
    rows_read = eligible = retained = 0
    with bed_path.open("w") as bed:
        for chunk in pd.read_csv(path, sep="\t", usecols=needed, dtype="string", chunksize=250_000):
            rows_read += len(chunk)
            ids = chunk["rsid"].str.extract(r"^rs([1-9][0-9]{0,17})$", expand=False).fillna("0").astype("int64")
            lo, hi = bounds(query, ids)
            has_query = hi > lo
            ids, chunk = lo[has_query], chunk.loc[has_query].copy()
            keep = selected[ids]
            ids, chunk = ids[keep], chunk.loc[keep]
            if len(np.unique(ids)) != len(ids) or seen[ids].any():
                raise ValueError("Prepared rsIDs are not unique in the original payload")
            seen[ids] = True
            retained += int(len(ids))
            chrom = chunk["chromosome"].map(AUTOSOMES).fillna(0).to_numpy(dtype="int64")
            pos = pd.to_numeric(chunk["base_pair_location"], errors="coerce").fillna(0).to_numpy(dtype=float)
            a = chunk["effect_allele"].map(BASE).fillna(0).to_numpy(dtype=np.uint8)
            b = chunk["other_allele"].map(BASE).fillna(0).to_numpy(dtype=np.uint8)
            use = ((chrom > 0) & (pos > 0) & (pos < 2**32) & (pos == np.trunc(pos))
                   & (a > 0) & (b > 0) & (a != b))
            eligible += int(use.sum())
            pair[ids[use]] = a[use] | b[use]
            pd.DataFrame({"chrom": chunk.loc[use, "chromosome"].radd("chr"),
                          "start": pos[use].astype("int64") - 1, "end": pos[use].astype("int64"),
                          "query": ids[use], "score": 0, "strand": "+"}
                         ).to_csv(bed, sep="\t", header=False, index=False)
    report.update(raw_rows_read=rows_read, selected_rows_found=retained, eligible_snvs=eligible)
    if retained != int(selected.sum()):
        raise ValueError("Prepared rsIDs cannot be reconciled with the raw payload")
    return pair


def read_bed(path):
    bed = pd.read_csv(path, sep="\t", names=BED, dtype={"chrom": str, "query": "int64", "strand": str})
    if not (bed["end"].eq(bed["start"] + 1).all()
            and bed["start"].ge(0).all() and bed["strand"].isin(["+", "-"]).all()):
        raise ValueError("Unexpected liftOver BED coordinates or strands")
    return bed.drop(columns=["end", "score"])


def lift_unique(source, destination, binary, chain, work, name):
    lifted = work / f"{name}.lifted.bed"
    rejected = work / f"{name}.unmapped.bed"
    subprocess.run([binary, "-multiple", source, chain, lifted, rejected], check=True)
    bed = read_bed(lifted)
    multiple = bed["query"].duplicated(keep=False)
    unique = bed.loc[~multiple].set_index("query", verify_integrity=True)
    if not unique.index.isin(destination).all() or not bed["query"].isin(destination).all():
        raise ValueError("liftOver returned an unknown BED identifier")
    return unique, pd.Index(bed.loc[multiple, "query"].unique())


def classify_coordinates(work, pair, control, panel, panel_ids, match, binary, forward_chain, reverse_chain):
    source = read_bed(work / "hg38.bed").set_index("query", verify_integrity=True)
    forward, fwd_multiple = lift_unique(work / "hg38.bed", source.index, binary, forward_chain, work, "forward")
    reverse_input = work / "hg19.unique.bed"
    forward.assign(end=forward["start"] + 1, query=forward.index, score=0)[BED].to_csv(
        reverse_input, sep="\t", header=False, index=False
    )
    reverse, rev_multiple = lift_unique(reverse_input, forward.index, binary, reverse_chain, work, "reverse")
    categories = np.full(len(match), "", dtype="S28")
    categories[source.index] = "forward_unmapped"
    categories[fwd_multiple] = "forward_multiple"
    categories[forward.index] = "reverse_unmapped"
    categories[rev_multiple] = "reverse_multiple"
    categories[reverse.index] = "reverse_disagrees"
    original = source.loc[reverse.index]
    reciprocal = reverse.index[(reverse == original).all(axis=1)]
    lifted = forward.loc[reciprocal]
    chr_num = lifted["chrom"].str.removeprefix("chr").map(AUTOSOMES).fillna(0).to_numpy(dtype=np.uint64)
    categories[reciprocal] = "outside_target_autosomes"
    autosomal = chr_num > 0
    target_rows = lifted.index[autosomal].to_numpy()
    loc = (chr_num[autosomal] << 32) | (lifted.loc[autosomal, "start"].to_numpy(dtype=np.uint64) + 1)
    alleles = pair[target_rows]
    minus = lifted.loc[autosomal, "strand"].eq("-").to_numpy()
    alleles[minus] = COMPLEMENT[alleles[minus]]

    # Compare the unordered pair after accounting for chain strand.
    position_only = np.sort(panel["locus"])
    loc_lo, loc_hi = bounds(position_only, loc)
    keys = (panel["locus"] << 4) | panel["pair"]
    coord_order = np.argsort(keys)
    lo, hi = bounds(keys[coord_order], (loc << 4) | alleles)
    counts = hi - lo
    categories[target_rows] = "no_reference_position"
    categories[target_rows[loc_hi > loc_lo]] = "allele_mismatch"
    categories[target_rows[counts > 1]] = "multiple_allele_matches"
    one = counts == 1
    rows, targets = target_rows[one], coord_order[lo[one]]
    ids = panel["rsid"][targets]
    id_lo, id_hi = bounds(panel_ids, ids)
    unique = (ids > 0) & (id_hi - id_lo == 1)
    categories[rows] = "unusable_reference_id"
    rows, targets = rows[unique], targets[unique]

    is_control = control[rows]
    controls = rows[is_control]
    categories[controls] = np.where(match[controls] == targets[is_control],
                                    "recovered_exact_target", "different_reference_target")
    rows, targets = rows[~is_control], targets[~is_control]
    already = np.isin(targets, match[match >= 0])
    categories[rows[already]] = "target_already_claimed"
    rows, targets = rows[~already], targets[~already]
    _, inverse, multiplicity = np.unique(targets, return_inverse=True, return_counts=True)
    clash = multiplicity[inverse] > 1
    categories[rows[clash]] = "query_collision"
    categories[rows[~clash]] = "accepted"
    return categories


def audit(raw, prepared, bim, synonyms, binary, forward, reverse, work, report):
    with Path(prepared).open() as handle:
        if handle.readline().split() != ["SNP", "P", "N"]:
            raise ValueError("Unexpected prepared MAGMA header")
        query = np.fromiter((int(line.split(maxsplit=1)[0][2:]) for line in handle), dtype=np.int64)
    query.sort()
    if not len(query) or (np.diff(query) <= 0).any():
        raise ValueError("Expected distinct prepared rsIDs")

    panel = panel_records(bim)
    panel_order = np.argsort(panel["rsid"])
    panel_order = panel_order[panel["rsid"][panel_order] > 0]
    panel_ids = panel["rsid"][panel_order]
    lo, hi = bounds(panel_ids, query)
    exact_present, exact = hi > lo, hi - lo == 1
    match = np.full(len(query), -1, dtype=np.int64)
    match[exact] = panel_order[lo[exact]]
    alias_present, aliases = accepted_synonyms(synonyms, query, panel_ids, panel_order, match, exact_present)

    control = exact & (query % 1000 == 0)
    rescue = ~exact_present & ~alias_present
    report["panel"] = {"rows": len(panel), "rsid_rows": len(panel_ids)}
    report["snps"].update(prepared=len(query), exact_id_present=int(exact_present.sum()),
                          exact_unique=int(exact.sum()),
                          ambiguous_exact_id=int((exact_present & ~exact).sum()),
                          synonyms=dict(aliases), coordinate_candidates=int(rescue.sum()))
    pair = source_snvs(raw, query, rescue | control, work / "hg38.bed", report["coordinate_inputs"])
    if report["coordinate_inputs"]["raw_rows_read"] != report["snps"]["input"]:
        raise ValueError("Raw PD row count differs from the original denominator")
    categories = classify_coordinates(work, pair, control, panel, panel_ids, match, binary, forward, reverse)
    categories[(rescue | control) & (pair == 0)] = "unsupported_source_variant"
    coordinate = Counter(categories[rescue].astype(str).tolist())
    controls = Counter(categories[control].astype(str).tolist())
    if "" in coordinate or "" in controls or not controls["recovered_exact_target"]:
        raise ValueError("Coordinate audit failed to classify all inputs or reproduce known targets")

    records_used = int(exact.sum()) + aliases["accepted"] + coordinate["accepted"]
    original = report["snps"]["input"]
    exact_count = int(exact.sum())
    report["snps"].update(
        dropped_at_harmonization=original - len(query),
        unmatched_after_exact=original - exact_count,
        unmatched_after_synonyms=original - exact_count - aliases["accepted"],
        coordinate_outcomes=dict(coordinate),
        accepted_total=records_used,
        final_unmatched=original - records_used,
        loss_fraction=(original - records_used) / original,
    )
    report["exact_positive_controls"] = dict(controls)
