"""Audit frozen central–peripheral results and extend the evidence atlas."""
from io import BytesIO
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

CP = Path("results/central-peripheral")
PREVIOUS = Path("results/scientific-enhancement-audit")
DATA = Path("data/central-peripheral")
PLAN = Path("exploratory/central-peripheral")
HPA = "hpa_brain"
TS2 = "ts2_body_ocular"
REFS = {
    "master": "2e882f1f4072cb839326e4d443b41cbbc8999097",
    "extension-fc3de24^{}": "fc3de2484842da2ec26f2fd350a55c81d98bf9b9",
    "audit/extension-fc3de24": "49150fcdc107f3138e5adb33402454e9da6728bd",
    "scientific-enhancement-design-v1^{}": "3cc9a8e37e00051ed9c53b28326fdaf0ed7452d9",
    "scientific-enhancement/design": "35ec08f68da4e8ada7117724d454e18ceb3c3d5c",
    "audit/scientific-enhancement-35ec08f": "2b76f2515b3a696dd9f896352661c2415609e7e2",
    "central-peripheral-design-v1^{}": "ebfebba8478b5cdc5aa2cddc901002db2282dd65",
    "central-peripheral-c8bc535^{}": "c8bc535bf951a87730a911376096290dbb508a31",
    "central-peripheral/design": "c8bc535bf951a87730a911376096290dbb508a31",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, **kwargs):
    return pd.read_csv(path, sep=kwargs.pop("sep", "\t"), float_precision="round_trip", **kwargs)


def sha(path, algorithm="sha256"):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def ledger(path):
    rows = [line.split(maxsplit=1) for line in path.read_text().splitlines()]
    for digest, file in rows:
        require(sha(file) == digest, f"Changed frozen file: {file}")
    return len(rows)


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")


def bh(p):
    return multipletests(p, method="fdr_bh")[1]


def families(effects, provenance):
    stats = read(CP / "families.tsv").set_index("family")
    axes = read(PLAN / "common_genes.tsv", dtype={"entrez": str}).entrez
    rows = []
    observed = set()
    for family, group in effects.groupby("family", sort=False):
        expected = stats.loc[family]
        atlas, endpoint, property_ = (group[key].iat[0] for key in ("atlas", "endpoint", "predictor"))
        k = {HPA: 48, TS2: 147}[atlas]
        per_family = read(CP / "families" / f"{family}.tsv").set_index("VARIABLE")
        core = ["n_genes", "beta", "beta_std", "se", "p", "q", "fdr_positive"]
        require(len(group) == k and group.VARIABLE.is_unique and len(per_family) == k
                and group.status.eq("tested").all() and expected.tested == k == expected.slots,
                f"Family membership changed: {family}")
        pd.testing.assert_frame_equal(group.set_index("VARIABLE")[core], per_family.loc[group.VARIABLE, core],
                                      check_dtype=False, check_exact=True)
        raw = DATA / "magma/families" / f"{family}.gsa.out"
        covar = DATA / "magma/families" / f"{family}.covar.tsv"
        magma = read(raw, sep=r"\s+", comment="#").set_index("VARIABLE")
        memo = provenance["magma_families"][family]
        run_qc = json.loads((Path("logs/central-peripheral/families") / f"{family}.qc.json").read_text())
        require(memo == run_qc and memo["passed"] and sha(raw) == memo["magma_output_sha256"]
                and sha(covar) == memo["covariate_sha256"]
                and sha(DATA / f"{atlas}.{property_}.parquet") == memo["property_sha256"]
                and sha(memo["command"][2]) == memo["raw_sha256"]
                and set(magma.index) == set(group.VARIABLE), f"Raw run ledger changed: {family}")
        for path, digest in memo["gate_sha256"].items():
            gate = Path(path)
            console = raw.with_name(f"{family}.console.log")
            require(sha(gate) == digest and json.loads(gate.read_text())["passed"]
                    and gate.stat().st_mtime < console.stat().st_mtime, f"Gate evidence changed: {family} {path}")
        require(read(covar, usecols=["GENE"], dtype=str).GENE.equals(axes), f"Gene axis changed: {family}")
        raw_header = raw.read_text().splitlines()
        require(all(line in raw_header for line in memo["header"])
                and "# CONDITIONED_HIDDEN = mean_expr (covar)" in raw_header
                and "# TEST_DIRECTION = one-sided, positive (set), one-sided, positive (covar)" in raw_header,
                f"Model metadata changed: {family}")
        magma = magma.loc[group.VARIABLE]
        require(magma.NGENES.eq(14746).all() and group.n_genes.eq(14746).all()
                and group.se.gt(0).all() and group.p.between(0, 1).all(), f"Invalid values: {family}")
        np.testing.assert_array_equal(magma[["BETA", "BETA_STD", "SE", "P"]], group[["beta", "beta_std", "se", "p"]])
        q = bh(group.p)
        np.testing.assert_allclose(group.q, q, rtol=1e-13, atol=0)
        passed = (q < .05) & group.beta.gt(0)
        require(passed.equals(group.fdr_positive) and passed.sum() == expected.discoveries
                and str(expected.top_label) == group.sort_values(["p", "VARIABLE"]).cell_type.iloc[0],
                f"Decision mismatch: {family}")
        rows.append({"family": family, "endpoint": endpoint, "atlas": atlas, "predictor": property_, "slots": k,
                     "tested": k, "n_genes": len(axes), "positive_beta": int(group.beta.gt(0).sum()),
                     "negative_beta": int(group.beta.lt(0).sum()), "nominal_p_lt_0_05": int(group.p.lt(.05).sum()),
                     "discoveries": int(passed.sum()), "min_p": float(group.p.min()), "min_q": float(q.min()),
                     "largest_discovery_p": group.loc[passed, "p"].max(), "largest_discovery_q": group.loc[passed, "q"].max(),
                     "max_abs_bh_delta": float(abs(q - group.q).max()), "gate_checks": len(memo["gate_sha256"]),
                     "raw_effects_equal": True})
        observed.add((endpoint, atlas, property_))
    require(len(rows) == len(observed) == len(stats) == 24 and len(effects) == 2340, "Incomplete family grid")
    return pd.DataFrame(rows)


def paired(effects, endpoint):
    keys = ["atlas", "cell_type"]
    fields = ["VARIABLE", "label_context", "n_cells", "n_donors"]
    values = ["beta", "beta_std", "se", "p", "q", "fdr_positive", "p_rank_within_family"]
    base = effects.loc[effects.endpoint.eq(endpoint)]
    first = base.loc[base.predictor.eq("primary"), keys+fields+values].set_index(keys)
    second = base.loc[base.predictor.eq("rank_sensitivity"), keys+fields+values].set_index(keys)
    pd.testing.assert_frame_equal(first[fields], second.loc[first.index, fields], check_exact=True)
    joined = first[fields].join(first[values].add_prefix("primary_")).join(second[values].add_prefix("rank_")).reset_index()
    joined["discovery_intersection"] = np.select(
        [joined.primary_fdr_positive & joined.rank_fdr_positive, joined.primary_fdr_positive, joined.rank_fdr_positive],
        ["both", "primary_only", "rank_only"], default="neither")
    joined["rank_minus_primary_beta_std"] = joined.rank_beta_std - joined.primary_beta_std
    joined["rank_minus_primary_p_rank"] = joined.rank_p_rank_within_family - joined.primary_p_rank_within_family
    joined["beta_sign_changed"] = np.sign(joined.rank_beta) != np.sign(joined.primary_beta)
    return joined


def supplement_rows(path, row_ids):
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(path) as book:
        require(book.testzip() is None, "Supplement workbook integrity check failed")
        strings = ["".join(s.itertext()) for s in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    return {int(row.get("r")): [strings[int(v.text)] if cell.get("t") == "s" else v.text
                               for cell in row.findall("m:c", ns) if (v := cell.find("m:v", ns)) is not None]
            for row in sheet.findall(".//m:row", ns) if int(row.get("r")) in row_ids}


def controls(provenance):
    xlsx = DATA / "provenance/supp-data-1.xlsx"
    expect = provenance["gates"]["schizophrenia_provenance"]["supplement_sha256"]
    require(sha(xlsx) == expect, "Supplement digest changed")
    archive_path = Path("data/raw/zenodo/all_data.zip")
    archive_md5 = sha(archive_path, "md5")
    require(archive_md5 == "cbb0b82b2ef0dfa4d7ebdfeed3930a28", "Publisher archive digest differs")
    sources = [
        ("hpa_archived_scz", 13, "Scz_new", "data/raw/central-peripheral/Scz_new.genes.out", "Schizophrenia",
         "Trubetskoy et al. (2022)", "Exact SNP file, accession and ancestry subset unresolved"),
        ("T2D_bundled", 17, "T2D_2", "data/magma/T2D_bundled.z.tsv", "Type II diabetes",
         "Xue et al. (2018)", "Study fingerprint and bundled data match. Exact upstream SNP-file identity unverified"),
        ("LDL_zenodo", 29, "LDL_q", "data/magma/LDL_zenodo.z.tsv", "LDL level (quantile)",
         "UK Biobank quantile LDL", "Study supplement identifies UK Biobank. Exact GWAS accession unverified"),
    ]
    supplement = supplement_rows(xlsx, {item[1] for item in sources})
    control_data = pd.concat([read(CP / "controls" / f"{panel}.tsv") for panel in [HPA, TS2]], ignore_index=True)
    rows = []
    prefix = "all_data/processed_gwas/tm_gwas/zscore"
    with ZipFile(archive_path) as archive:
        require(not any(name.lower().endswith(".genes.raw") for name in archive.namelist()), "Unexpected correlation file")
        for control, row_id, name, path, label, study, limitation in sources:
            path = Path(path)
            member = f"{prefix}/{name}.genes.out"
            content = archive.read(member)
            scores = read(BytesIO(content), sep=r"\s+", dtype={"GENE": str})
            require(scores.GENE.is_unique and scores.P.between(0, 1).all(), f"Score validity failure: {control}")
            standardized = scores[["GENE", "ZSTAT", "NSNPS"]].set_axis(["entrez", "z", "nsnps"], axis=1)
            if control == "hpa_archived_scz":
                require(content == path.read_bytes(), "Schizophrenia archived bytes differ")
            else:
                pd.testing.assert_frame_equal(standardized, read(path, dtype={"entrez": str}), check_exact=True)
            if control == "T2D_bundled":
                script = ('x <- seismicGWAS::t2d_magma[, c("GENE","ZSTAT","NSNPS")]; '
                          'write.table(x, stdout(), sep="\\t", quote=FALSE, row.names=FALSE)')
                output = subprocess.check_output(["Rscript", "--vanilla", "-e", script])
                bundled = read(BytesIO(output), dtype={"GENE": str}).set_axis(standardized.columns, axis=1)
                pd.testing.assert_frame_equal(standardized, bundled, check_exact=True)
            fingerprint = int(scores.P.lt(.05).sum()), int((bh(scores.P) < .05).sum())
            published = supplement[row_id]
            require(published[0] == label and fingerprint == tuple(map(int, published[2:4])), f"Study fingerprint: {control}")
            tested = control_data.loc[control_data.control.eq(control)]
            require(len(tested) == (48 if control == "hpa_archived_scz" else 147), f"Control family changed: {control}")
            np.testing.assert_allclose(tested.q, bh(tested.p), rtol=1e-13)
            passed = tested.prespecified_target & tested.beta.gt(0) & tested.q.lt(.05)
            require(passed.equals(tested.target_passed) and passed.any(), f"Failed target: {control}")
            rows.append({"control": control, "study": study, "archive_member": member,
                         "archive_md5": archive_md5, "member_sha256": hashlib.sha256(content).hexdigest(),
                         "analysis_input_sha256": sha(path), "supplement_row": row_id, "study_n": int(published[1]),
                         "archived_genes": len(scores), "archived_n_min": int(scores.N.min()), "archived_n_max": int(scores.N.max()),
                         "archived_nominal_genes": fingerprint[0], "archived_bh_genes": fingerprint[1],
                         "overlap_genes": int(tested.n_genes.iloc[0]), "control_family_slots": len(tested),
                         "targets_passed": int(passed.sum()), "ld_file_available": False, "limitations": limitation})
    return pd.DataFrame(rows), control_data.loc[control_data.prespecified_target]


def integrate(effects):
    base = read(PREVIOUS / "evidence_matrix.tsv")
    keys = ["trait", "atlas", "cell_type"]
    base.insert(1, "atlas", TS2)
    payload = ["family", "n_genes", "family_slots", "beta", "beta_std", "se", "p", "q", "p_rank_within_family",
               "fdr_positive", "status", "gate_record"]
    first = effects.loc[effects.predictor.eq("primary")].rename(columns={"endpoint": "trait"})
    second = effects.loc[effects.predictor.eq("rank_sensitivity")].rename(columns={"endpoint": "trait"})
    join = first.set_index(keys)[["label_context", *payload]].rename(columns={c: f"aggregate_primary_{c}" for c in payload})
    join = join.join(second.set_index(keys)[payload].add_prefix("aggregate_rank_"), validate="one_to_one")
    new = base.set_index(keys).join(join, how="outer", validate="one_to_one").reset_index()
    new["legacy_evidence_applicable"] = new.atlas.eq(TS2)
    new.loc[new.atlas.eq(HPA), "atlas_release"] = "HPA 26.0"
    accession = base[["trait", "accession"]].drop_duplicates().set_index("trait").accession
    new["accession"] = new.trait.map(accession)
    order = base.set_index(keys).index
    rejoined = new.set_index(keys).loc[order, base.set_index(keys).columns]
    pd.testing.assert_frame_equal(base.set_index(keys), rejoined, check_dtype=False, check_exact=True)
    require(len(base) == 882 and len(new) == 1170 and not new.duplicated(keys).any()
            and new.aggregate_primary_family.notna().all() and new.aggregate_rank_family.notna().all(),
            "Evidence atlas axes changed")
    return new


def main(out, log):
    out.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    for ref, expected in REFS.items():
        actual = subprocess.check_output(["git", "rev-parse", ref], text=True).strip()
        require(actual == expected, f"Frozen ref moved: {ref}")
    ledgers = [CP / "checksums.sha256", PREVIOUS / "checksums.sha256",
               Path("results/gwas-extension/checksums.sha256"), Path("results/scientific-enhancement/checksums.sha256"),
               PLAN / "inputs.sha256"]
    verified = {str(path): ledger(path) for path in ledgers}
    effects = read(CP / "effects.tsv")
    provenance = json.loads((CP / "provenance.json").read_text())
    audit = families(effects, provenance)
    ad, pd_props = paired(effects, "AD_bellenguez2022"), paired(effects, "PD_nalls2019")
    sources, targets = controls(provenance)
    matrix = integrate(effects)
    frames = {"family_audit.tsv": audit, "ad_intersections.tsv": ad, "pd_properties.tsv": pd_props,
              "control_provenance.tsv": sources, "control_targets.tsv": targets, "evidence_atlas.tsv": matrix}
    for name, frame in frames.items():
        save(frame, out / name)
    report(out / "AUDIT.md", audit, ad, pd_props)
    qc = {"passed": True, "refs": REFS, "ledger_files_verified": verified, "families": len(audit),
          "slots": len(effects), "null_families": int(audit.discoveries.eq(0).sum()), "controls": len(sources),
          "evidence_atlas_rows": len(matrix), "prior_ts2_rows_preserved": int(matrix.legacy_evidence_applicable.sum()),
          "new_association_models": 0, "audit_code_sha256": sha(__file__)}
    text = json.dumps(qc, indent=2, sort_keys=True) + "\n"
    log.write_text(text)
    (out / "audit.qc.json").write_text(text)
    files = sorted([*frames, "AUDIT.md", "audit.qc.json"])
    (out / "checksums.sha256").write_text("".join(f"{sha(out / name)}  {out / name}\n" for name in files))


def report(path, audit, ad, pd_props):
    counts = int(audit.discoveries.eq(0).sum())
    lines = ["# Central–peripheral release audit and evidence atlas", "",
             f"All {len(audit)} frozen families and {audit.slots.sum():,} effects agree with raw MAGMA output and published family exports. "
             f"{counts} families had zero discoveries. Every family contains 48 HPA or 147 TS2 slots on 14,746 genes. "
             "Family-level BH was independently recomputed. Gate hashes and completion order were checked against the corresponding MAGMA console files. "
             "No association models or new hypothesis tests were run.", "",
             "## AD discovery intersections", "",
             "| Atlas | Both | Primary only | Rank only | Neither |",
             "| --- | ---: | ---: | ---: | ---: |"]
    for atlas, panel in ad.groupby("atlas"):
        n = panel.discovery_intersection.value_counts()
        lines.append(f"| {atlas} | {n.get('both', 0)} | {n.get('primary_only', 0)} | {n.get('rank_only', 0)} | {n.get('neither', 0)} |")
    lines += ["", "The HPA intersection contains " + ", ".join(ad.loc[ad.atlas.eq(HPA) & ad.discovery_intersection.eq("both"), "cell_type"])
              + ". The TS2 intersection includes intermediate monocytes and macrophages and retains the ocular microglial annotation as ocular. "
              "This is within-atlas reproducibility of the discovery decision across two properties. Cross-atlas cell-label equivalence and shared causal genes were not tested.",
              "", "## PD transformation discrepancies", ""]
    for atlas, panel in pd_props.groupby("atlas"):
        lead = panel.loc[panel.primary_p.idxmin()]
        first = panel.primary_fdr_positive.sum()
        second = panel.rank_fdr_positive.sum()
        signs = panel.beta_sign_changed.sum()
        lines += [f"- {atlas} had {first} primary and {second} rank discoveries, with {signs} coefficient sign changes "
                  f"among all {len(panel)} labels. The primary lead, {lead.cell_type}, had "
                  f"standardized β {lead.primary_beta_std:.4g}, q {lead.primary_q:.4g} and rank-property "
                  f"standardized β {lead.rank_beta_std:.4g}, q {lead.rank_q:.4g}. "
                  f"The number of nominal p <0.05 slots changed from {panel.primary_p.lt(.05).sum()} "
                  f"to {panel.rank_p.lt(.05).sum()}."]
    ts2_primary_calls = pd_props.loc[pd_props.atlas.eq(TS2) & pd_props.primary_fdr_positive]
    if len(ts2_primary_calls):
        lines += ["", f"Of the {len(ts2_primary_calls)} PD TS2 primary discoveries, "
                  f"{ts2_primary_calls.rank_beta.gt(0).sum()} retained a positive rank-property coefficient and "
                  f"{ts2_primary_calls.rank_p.lt(.05).sum()} retained nominal p <0.05. Their rank q-values ranged from "
                  f"{ts2_primary_calls.rank_q.min():.3g} to {ts2_primary_calls.rank_q.max():.3g}."]
    lines += ["", "The PD properties change the predictor itself. The source genes, LD input, mean-expression adjustment, model direction, and number of BH slots remain fixed. "
              "The discrepancy is sensitivity to the expression definition. The observed coefficient changes and rank shifts do not supply an inferential test of differences.", "",
              "## Control provenance", "",
              "All archived score tables reproduced their Lai supplementary nominal and gene-BH fingerprints. The T2D package object equals the Zenodo T2D_2 score table after standardization, "
              "linking the control to Xue et al. The LDL quantile member identifies UK Biobank and carries gene-wise N=343,621. The schizophrenia member matches the Trubetskoy et al. entry, "
              "with archived gene-wise N up to 161,405 and the published study count of 320,404. These links identify studies or archive inputs. Exact upstream SNP-file accessions and the schizophrenia "
              "ancestry subset remain unresolved. The package and archive supply gene scores without matched MAGMA correlation files. Phenotype controls remain mean-adjusted OLS checks, with LD-aware "
              "compatibility established by the synthetic and original AD replay. [Lai et al. and supplements](https://doi.org/10.1038/s41467-025-63753-z) · [Archive](https://zenodo.org/records/15582078) · [Xue et al.](https://doi.org/10.1038/s41467-018-04951-w) · [Trubetskoy et al.](https://doi.org/10.1038/s41586-022-04434-5)", "",
              "## Evidence atlas", "",
              "The atlas has one row per endpoint × atlas × label. The 882 TS2 rows retain every original evidence-matrix value. The 288 HPA rows carry only applicable aggregate-expression results. "
              "Primary and rank properties retain their own effects, q-values, family IDs and gates. Missing legacy evidence on HPA is structural. There is no score, pooled q-value or imputation.", "",
              "- [All 24 family checks](family_audit.tsv) · [AD label-level intersections](ad_intersections.tsv) · [PD label-level discrepancies](pd_properties.tsv)",
              "- [Control sources](control_provenance.tsv) · [Control targets](control_targets.tsv) · [Frozen HPA marker pairs](../central-peripheral/hpa_marker_pairs.tsv) · [Integrated evidence atlas](evidence_atlas.tsv) · [Audit and immutable references](audit.qc.json)"]
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
