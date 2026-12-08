"""Assemble complete access/candidate coverage without running production models."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import yaml

from loci import digest, require, tsv
from paired_qc import inspect_pairs
from seismic_ts2.commit_ids import remap_commit

PLAN=Path("exploratory/ad-myeloid-plasma/preflight/intake.yaml")
SOURCE_ACCESS = {
    "bellenguez": ("GRCh38","local_regional_harmonization","Publisher checksum and signed alleles verified; SNP N varies."),
    "blueprint": ("GRCh38","indexed_regional_access_blocked","r7 directory and complete TBI verified. Regional HTTPS connection failed; ancestry and conditional lead coverage still unverified."),
    "alasoo": ("GRCh38","indexed_regional_access_blocked","r7 metadata and complete TBI verified. Regional HTTPS connection failed; ancestry and conditional lead coverage still unverified."),
    "miga_mfg": ("GRCh38","unindexed_publisher_nominal","No publisher index or regional endpoint found. Full gzip export outside regional-only scope."),
    "miga_stg": ("GRCh38","unindexed_publisher_nominal","No publisher index or regional endpoint found. Full gzip export outside regional-only scope."),
    "miga_tha": ("GRCh38","unindexed_publisher_nominal","No publisher index or regional endpoint found. Full gzip export outside regional-only scope."),
    "miga_svz": ("GRCh38","unindexed_publisher_nominal","No publisher index or regional endpoint found. Full gzip export outside regional-only scope."),
    "ukb_ppp": ("GRCh38 documented; file unverified","controlled_access_no_regional_payload","Anonymous S3 403 and Synapse file-handle READ only; official file layout provides no certified regional subset. UKB overlap and independent leads unresolved."),
    "decode": ("GRCh38 documented; file unverified","token_and_region_endpoint_required","Authorized publisher token and candidate-region exports required. Exact variant format, overlap and Icelandic signed LD are unresolved."),
}
BASE=Path("data/ad-molecular-preflight")


def write(path,rows):
    with path.open("w") as handle:
        writer=csv.DictWriter(handle,rows[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(out,logs):
    loci=tsv(out/"loci.tsv")
    ids={r["entrez"] for r in loci}
    cfg=yaml.safe_load(PLAN.read_text())
    proof=json.loads(Path("results/central-peripheral-audit/audit.qc.json").read_text())
    refs=proof["refs"] | {"ad-myeloid-plasma-candidates-v1^{}":
                          "144038a"}
    for ref, commit in refs.items():
        actual=subprocess.check_output(["git","rev-parse",ref],text=True).strip()
        require(actual.startswith(remap_commit(commit)),f"Frozen Git reference moved: {ref}")
    sources,coverage=[],[]
    assays={(r["source"],r["entrez"]):r["assay_id"] for r in tsv(out/"assays.tsv") if r["assay_role"]=="primary"}
    ad={r["entrez"]:r for r in tsv(out/"ad_coverage.tsv")}
    require(ids==set(ad) and len(ids)==64,"Candidate AD coverage differs")
    eqtl={}
    source_qc={}
    for s in ("blueprint","alasoo"):
        source_qc[s]=json.loads((logs/f"{s}.qc.json").read_text())
        source_path=BASE/s
        eqtl[s]={p.name.split(".")[0]:json.loads(p.read_text()) for p in source_path.glob("*.tsv.json")}
        require(set(eqtl[s])<=ids,"Held or unexpected eQTL results")
        for gene,row in eqtl[s].items():
            require(digest(source_path/f"{gene}.tsv.gz")==row["sha256"],"Changed regional eQTL artifact")
    for source,s in cfg["sources"].items():
        build,access,notes=SOURCE_ACCESS[source]
        planned=sum(name==source for name,_ in assays) if source in ("ukb_ppp","decode") else 64
        completed=64 if source=="bellenguez" else len(eqtl.get(source,{}))
        if source in eqtl and completed==64:
            access="regional_rows_retrieved"
            notes="Regional files retrieved. Study ancestry, effect scale, pair-specific LD and licensed independent leads remain prefit gates."
        sources.append({"source":source,"dataset":s["dataset"],"sample_n":s.get("n",s.get("nominal_n")),
                        "ancestry":s.get("ancestry",s.get("cohort")),"build":build,
                        "nominal_artifact":s.get("nominal_url",s.get("file","see assay table and source ledger")),
                        "annotation_eligible_loci":planned,"completed_regional_loci":completed,
                        "access":access,"production_ready":False,"notes":notes})
        for gene in loci:
            k=gene["entrez"]
            oid=assays.get((source,k),"")
            e=eqtl.get(source,{}).get(k)
            status=access
            n=""
            if source=="bellenguez":
                n=ad[k]["variants_retained"]
            if source in ("ukb_ppp","decode") and not oid:
                status="no_assay_meets_metadata_mapping"
            if e is not None:
                status="retrieved_passed_source_qc" if e["gate_passed"] else "retrieved_held_source_qc"
                n=e["counts"]["retained"]
            coverage.append({"source":source,"entrez":k,"symbol":gene["symbol"],"locus":f'{gene["chrom"]}:{gene["grch38_start"]}-{gene["grch38_end"]}',
                             "assay_id":oid,"regional_status":status,"retained_variants":n,"production_ready":False})
    write(out/"source_access.tsv",sources)
    write(out/"coverage.tsv",coverage)
    paired=inspect_pairs(BASE,{r["entrez"]:r for r in loci},eqtl)
    paired.to_csv(out/"paired_harmonization.tsv",sep="\t",index=False)
    gates={name:json.loads((logs/f"{name}.qc.json").read_text()) for name in ("loci","reference","assays","ad","ld")}
    synthetic=json.loads((out/"synthetic.qc.json").read_text())
    require(synthetic["passed"] and gates["ad"]["passed"],"Completed numeric preflight gate failed")
    payload={"preserved_refs":refs,"scope_loci":len(ids),"frozen_holds_excluded":11,
             "molecular_locus_source_slots":len(coverage)-64,"source_status":source_qc,
             "retrieved_region_checksums_and_qc":eqtl,
             "checks":gates,"synthetic_tests_passed":True,"production_fits":0,
             "unconditioned_molecular_pairs_checked":len(paired),
             "primary_conditioned_coverage_assessed":False,"production_ready":False,
             "intake_config_sha256":digest(PLAN),"local_gwas_regions_sha256":digest(BASE/"ad_cis_regions.tsv.gz"),
             "metadata_sha256":{name:digest(BASE/"meta"/name) for name in (
                 "ebimeta_r7.tsv","eqtl_columns.md","QTD000001.all.tsv.gz.tbi","QTD000021.all.tsv.gz.tbi",
                 "ukb_inventory.json","phase3.panel","decode_sheet_0.json")}}
    (out/"preflight.qc.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n")
    a=gates["ad"]
    regional_total=sum(len(items) for items in eqtl.values())
    n_ad=a["counts"]["retained_unique"]
    ld=gates["ld"]
    overlaps="No QTL locus completed nominal retrieval."
    if len(paired):
        overlaps=(f"Real nominal pairs underwent genomic-key, ALT-frequency and reference-LD coverage checks "
                  f"in {len(paired)} windows. {int(paired.coverage_count_pass.sum())} met the preliminary "
                  "100-SNP and 80%-coverage gates. The independent-lead and conditional gates remain pending.")
    both=len({gene for name,gene in assays if name=="ukb_ppp"}&{gene for name,gene in assays if name=="decode"})
    report=f"""# AD molecular preflight and access audit

Production fitting remains held. The 64 frozen eligible windows mapped uniquely by reciprocal lift. All 11 APOE/MHC holds were excluded from the query lists. The 64 windows merge to {gates['reference']['windows']} GRCh38 reference intervals. No molecular association model was run.

## Source coverage

| Source | Cohort size | Metadata-eligible candidate slots | Loci with regional payload |
| --- | ---: | ---: | ---: |
"""
    for row in sources:
        report+=f"| {row['source']} | {row['sample_n']:,} | {row['annotation_eligible_loci']} | {row['completed_regional_loci']} |\n"
    report+=f"""
Metadata eligibility indicates a pinned gene query or eligible reviewed assay. It is distinct from a molecular association, assay performance, or variant coverage. The 64 × 8 molecular source grid is fully listed, with unavailable variant counts left blank. There are {regional_total} completed molecular regional files and zero production-ready pairs. UKB-PPP and deCODE have {both} matched candidate genes in common at the annotation level. Primary assays were chosen by the frozen lexical assay-ID rule, with the additional eligible deCODE assay retained for sensitivity.

- **eQTL Catalogue.** Both release-7 Tabix indexes were obtained, checksummed and parsed. The BLUEPRINT BGZF header also matched the published format. Indexed GETs were intermittent and the complete 64-locus retrieval failed from this workspace. The 191 BLUEPRINT and 84 Alasoo samples do not yet have certified source-subset ancestry, effect SD scales, and publisher-defined independent cis leads for these pairs. [eQTL Catalogue access](https://www.ebi.ac.uk/eqtl/Data_access/)
- **MiGA.** The open publisher entry names MFG, STG, THA and SVZ nominal EUR files with N of 63, 55, 53 and 45 samples. Cohorts overlap across regions. There is no published coordinate index for these specific files. Full-file transfer was outside the requested scope. [MiGA release](https://zenodo.org/records/4118605) · [Authors’ sample counts](https://github.com/RajLabMSSM/MiGA_public_release)
- **UKB-PPP.** The public Synapse folder metadata enumerate 2,940 versioned Discovery EUR objects. Publisher ST3 and the inventory identify 14 primary reviewed targets among the eligible genes. Anonymous AWS returned 403 and Synapse file-handle access reported READ only. A regional export under the provider’s access terms and an overlap determination with Bellenguez are still required. [UKB-PPP data registry](https://registry.opendata.aws/ukbppp/) · [Study](https://doi.org/10.1038/s41586-023-06592-6)
- **deCODE.** Ferkingstad ST01 identifies 16 primary eligible target aptamers. The portal requires a publisher token for file access, and the underlying region-serving format and accession paths were not verified. Icelandic signed LD and AD cohort overlap are unresolved. [Study and supplement](https://doi.org/10.1038/s41588-021-00978-w) · [Portal](https://download.decode.is/form/folder/proteomics)

## Harmonization and LD

The checksum-pinned local AD file yielded {n_ad:,} distinct ALT-oriented usable SNPs across all 64 intervals. The audit recorded {a['technical_filtered_rows']} technical exclusions after the prespecified biallelic, frequency and palindromic filters ({a['technical_loss_fraction']:.2%}). Every retained REF matched the scoped hg38 reference. AD source SNP sample sizes varied within every planned window. The pairwise conditional N gate must therefore be reapplied on the eventual matched and conditioned axis.

All 503 frozen reference samples matched the IGSR phase-3 European panel. A total of {ld['coverage_counts']['matched']:,} AD SNPs ({ld['fraction_AD_eligible_matching_LD']:.2%}) had an orientable GRCh37 BIM row after assembly conversion. This is an AD–LD metadata check. No paired molecular signed LD matrix was available. The EUR panel remains provisional for compatible EUR pairs and cannot establish strong Icelandic confirmation. {overlaps} [IGSR phase 3](https://www.internationalgenome.org/category/phase-3/)

Synthetic checks passed for allele orientation, duplicate handling, reviewed single-gene assay selection, shared-lead coverage, direct conditional-regression equivalence, singular LD rejection, and discrimination of shared versus distinct signals. The Python fixtures also verified Tabix virtual offsets and regional reference coordinates. The frozen posterior priors, thresholds, ancestry and coverage rules are listed in the intake config. Source-specific independence leads, effect scales, participant overlap and candidate-pair LD coverage still need evidence before production.

[Source ledger](source_access.tsv) · [All per-gene coverage](coverage.tsv) · [Pinned assays](assays.tsv) · [AD variant coverage](ad_coverage.tsv) · [Paired harmonization](paired_harmonization.tsv) · [Synthetic controls](synthetic.qc.json) · [Provenance](preflight.qc.json)
"""
    (out/"PREFLIGHT.md").write_text(report)
    files=("PREFLIGHT.md","source_access.tsv","coverage.tsv","assays.tsv","loci.tsv","ad_coverage.tsv",
           "synthetic.qc.json","ld.qc.json","paired_harmonization.tsv","preflight.qc.json")
    (out/"checksums.sha256").write_text("".join(f"{digest(out/f)}  {out/f}\n" for f in sorted(files)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
