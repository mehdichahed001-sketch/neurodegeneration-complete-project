"""Evaluate available source/variant evidence without opening an ineligible model."""
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

import pandas as pd
import yaml

from loci import digest, freeze_candidates, require, tsv
from harmonize import PALINDROMIC
from seismic_ts2.commit_ids import remap_commit

PREFLIGHT = Path("results/ad-molecular-preflight")
LOCAL = Path("data/ad-molecular-preflight")
META = Path("data/ad-molecular-gates/meta")
WORK = META.parent
FROZEN_PLAN = Path("exploratory/ad-myeloid-plasma/preflight/intake.yaml")
NS = {"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RELID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
KEY = ["chrom","pos","ref","alt"]


def sheets(path,names):
    out={}
    with ZipFile(path) as archive:
        require(archive.testzip() is None,f"Invalid supplement: {path}")
        book = ElementTree.fromstring(archive.read("xl/workbook.xml"))
        rel = {r.get("Id"):r.get("Target")
               for r in ElementTree.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        strings=["".join(r.itertext()) for r in ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))]
        for sheet in book.findall(".//m:sheet",NS):
            title=sheet.get("name")
            if title not in names:
                continue
            source=ElementTree.fromstring(archive.read("xl/"+rel[sheet.get(RELID)]))
            out[title]=[{re.match("[A-Z]+",c.get("r"))[0]:
                         strings[int(value.text)] if c.get("t")=="s" else value.text
                         for c in row.findall("m:c",NS) if (value:=c.find("m:v",NS)) is not None}
                        for row in source.findall(".//m:row",NS)]
    require(set(out)==set(names),"Publisher workbook sheet identity differs")
    return out


def ancestry():
    names=("Supplementary Table 1","Supplementary Table 2")
    table=sheets(META/"catalogue_supp.xlsx",names)
    header=table[names[0]][0]
    require([header.get(k) for k in "ABCDEFG"]==["Study","Sample Size","EUR","AFR","SAS","EAS","Unassigned"],
            "Catalogue ancestry headers differ")
    output=[]
    specs=[("alasoo","Alasoo_2018","Alasoo_2018.macrophage_naive","QTD000001",84),
           ("blueprint","BLUEPRINT","BLUEPRINT.monocyte","QTD000021",191)]
    for source,study,group,dataset,n in specs:
        row,=[row for row in table[names[0]] if row.get("A")==study]
        exact,=[row for row in table[names[1]] if row.get("A")==group]
        total,eur,afr,sas,eas,unassigned=[int(row[k]) for k in "BCDEFG"]
        require(eur+afr+sas+eas+unassigned==total and int(exact["D"])==n,"Catalogue cohort crosswalk differs")
        output.append({"source":source,"dataset":dataset,"study_donors":total,"dataset_donors":n,
                       "EUR":eur,"AFR":afr,"SAS":sas,"EAS":eas,"unassigned":unassigned,
                       "ancestry_gate":"supported_eur_cohort" if eur==total else "held_incomplete_ancestry_assignment",
                       "source_link":"https://doi.org/10.1038/s41588-021-00924-w"})
    return output


def published_ad_leads(loci):
    table=sheets(META/"bellenguez_supp.xlsx",["Supplementary Table 3","Supplementary Table 4","Supplementary Table 5"])
    lead=[]
    for locus in loci:
        chrom=locus["chrom"][3:]
        lo,hi=int(locus["grch38_start"]),int(locus["grch38_end"])
        in_window=lambda c,p:c==chrom and p.isdigit() and lo<=int(p)<=hi
        main=[r for r in table["Supplementary Table 5"] if r.get("A","").startswith("rs")
              and in_window(r.get("B",""),r.get("C",""))]
        conditional=[(name,r) for name in ("Supplementary Table 3","Supplementary Table 4")
                     for r in table[name] if r.get("B","").startswith("rs") and in_window(r.get("C",""),r.get("D",""))]
        for r in main:
            alleles=frozenset(r["F"].split("/"))
            lead.append({"entrez":locus["entrez"],"symbol":locus["symbol"],"kind":"published_sentinel",
                         "workbook_table":"5","rsid":r["A"],"chrom":r["B"],"position":r["C"],"alleles":r["F"],
                         "is_palindromic":alleles in PALINDROMIC,"publisher_locus":r.get("E","NA")})
        for name,r in conditional:
            lead.append({"entrez":locus["entrez"],"symbol":locus["symbol"],"kind":"conditional_table_entry",
                         "workbook_table":name[-1],"rsid":r["B"],"chrom":r["C"],"position":r["D"],
                         "alleles":"NA","is_palindromic":"NA","publisher_locus":r.get("A","NA")})
    return lead


def qtl_certificate():
    path=META/"alasoo_credible_sets.tsv.gz"
    if not path.exists() or not path.stat().st_size:
        return {"table_status":"unavailable","ADAM10_rows":None,"independent_leads_certified":False}
    hits=[]
    try:
        with gzip.open(path,"rt") as stream:
            read=csv.DictReader(stream,delimiter="\t")
            cols=read.fieldnames
            require(cols and any(c in cols for c in ("molecular_trait_id","gene_id","phenotype_id")),
                    "Unexpected Catalogue credible set header")
            for row in read:
                if any((row.get(k) or "").split(".")[0]=="ENSG00000137845"
                       for k in ("molecular_trait_id","gene_id","phenotype_id")):
                    hits.append(row)
    except (EOFError,OSError,ValueError) as err:
        return {"table_status":"incomplete_or_unverified","bytes":path.stat().st_size,
                "ADAM10_rows":None,"independent_leads_certified":False,"failure":str(err)}
    outcome={"table_status":"complete","sha256":digest(path),"ADAM10_rows":len(hits),"independent_leads_certified":False,
             "note":"An absence of published credible sets does not certify single-signal architecture. Presence alone is not a same-source conditional lead certificate."}
    if hits:
        outcome["published_credible_set_labels"]=sorted({str(r.get("cs_id",r.get("credible_set_id","NA"))) for r in hits})
    return outcome


def adam10(leadlist,prefit,qtls):
    out=[r for r in leadlist if r["entrez"]=="102"]
    lead,=[r for r in out if r["kind"]=="published_sentinel"]
    require(lead["rsid"]=="rs602602" and lead["position"]=="58764824" and lead["is_palindromic"],
            "Published ADAM10 lead identity differs")
    variants=json.loads((META/"ad_frozen_source_variants.json").read_text())
    src,=[r for r in variants if r["hm_rsid"]=="rs602602"]
    require(set((src["hm_effect_allele"],src["hm_other_allele"]))==set(lead["alleles"].split("/"))
            and src["hm_pos"]==lead["position"],"AD file allele or position differs from Table 5")
    ad=pd.read_csv(LOCAL/"ad_cis_regions.tsv.gz",sep="\t")
    qtl=pd.read_csv(LOCAL/"alasoo/102.tsv.gz",sep="\t")
    ld=pd.read_csv(LOCAL/"ld_orientation.tsv.gz",sep="\t",usecols=KEY)
    require(digest(LOCAL/"alasoo/102.tsv.gz")==qtls["sha256"],"Frozen ADAM10 payload changed")
    keep=ad.merge(qtl,on=KEY,suffixes=("_ad","_qtl"),validate="one_to_one").merge(ld,on=KEY,validate="one_to_one")
    keep=keep.loc[(keep.af_alt_ad-keep.af_alt_qtl).abs().le(.15)]
    require(len(keep)==int(prefit["shared_freq_and_ld"]),"ADAM10 axis did not reproduce")
    require(not (ad.chrom.eq("chr15")&ad.pos.eq(int(lead["position"]))).any(),"Excluded lead retained")
    sizes=keep.cases+keep.controls
    median=int(sizes.median())
    fail=keep.loc[(sizes-median).abs()>.05*median]
    exceptional=[]
    for row in fail.itertuples():
        ident,=[r["hm_rsid"] for r in variants if r["hm_variant_id"]==f"{row.chrom[3:]}_{row.pos}_{row.ref}_{row.alt}"]
        exceptional.append({"rsid":ident,"grch38":f"{row.chrom}:{row.pos}:{row.ref}:{row.alt}",
                            "n_ad":int(row.cases+row.controls),"cases":int(row.cases),"controls":int(row.controls),
                            "n_alasoo":int(row.n)})
    require(len(exceptional)==int(prefit["ad_n_outside_5pct"]),"AD sample-size discrepancy changed")
    return {"published_AD_sentinel":lead | {"source_ref":src["hm_other_allele"],"source_alt":src["hm_effect_allele"],
                                             "source_n":int(src["n_cas"])+int(src["n_con"]),
                                             "eligible_under_frozen_alleles":False},
            "additional_published_conditional_rows_within_window":len(out)-1,
            "matched_snps":len(keep),"shared_fraction":float(prefit["shared_fraction_smaller_axis"]),
            "ad_n_median":median,"ad_n_min":int(sizes.min()),"ad_n_max":int(sizes.max()),
            "alasoo_n_min":int(keep.n.min()),"alasoo_n_max":int(keep.n.max()),
            "unconditioned_axis_n_outlier_variants":exceptional,
            "conditional_axis_tested":False,"alasoo_lead_certificate":qtl_certificate(),"production_ready":False}


def table(path,rows):
    with path.open("w") as stream:
        writer=csv.DictWriter(stream,rows[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(output,logs):
    loci=tsv(PREFLIGHT/"loci.tsv")
    require({r["entrez"] for r in loci}=={r["entrez"] for r in freeze_candidates()} and len(loci)==64,"Scope changed")
    pre=json.loads((PREFLIGHT/"preflight.qc.json").read_text())
    refs=pre["preserved_refs"] | {"ad-molecular-preflight-b86410a^{}":"3332b2e",
                                  "exploratory/ad-molecular-preflight":"3332b2e"}
    for ref, commit in refs.items():
        require(subprocess.check_output(["git","rev-parse",ref],text=True).strip().startswith(remap_commit(commit)),f"Ref moved: {ref}")
    for file in (PREFLIGHT/"checksums.sha256").read_text().splitlines():
        sha,path=file.split(maxsplit=1)
        require(digest(path)==sha, f"Preflight artifact changed: {path}")
    config=yaml.safe_load(FROZEN_PLAN.read_text())
    frozen=subprocess.check_output(["git","show",f"3332b2e:{FROZEN_PLAN}"])
    require(frozen==FROZEN_PLAN.read_bytes() and not config["production_fitting_allowed"],"Intake plan changed")
    require(json.loads((PREFLIGHT/"synthetic.qc.json").read_text())["passed"],"Frozen synthetic gate did not pass")
    lead_rows=published_ad_leads(loci)
    ancestry_rows=ancestry()
    g=adam10(lead_rows,tsv(PREFLIGHT/"paired_harmonization.tsv")[0],
             pre["retrieved_region_checksums_and_qc"]["alasoo"]["102"])
    sources={s:json.loads((logs/f"{s}.qc.json").read_text()) for s in ("alasoo","blueprint")}
    qtl_payloads={s:{p.name.split(".")[0]:json.loads(p.read_text()) for p in (WORK/s).glob("*.tsv.json")} for s in sources}
    earlier={(r["source"],r["entrez"]):r for r in tsv(PREFLIGHT/"coverage.tsv")}
    require(all(len(source)==sources[s]["completed_loci"] for s,source in qtl_payloads.items()),"QTL totals differ")
    for s,source in qtl_payloads.items():
        require(set(source)<={r["entrez"] for r in loci},"Unknown regional payload")
        for key,item in source.items():
            require(digest(WORK/s/f"{key}.tsv.gz")==item["sha256"],"Changed regional QTL payload")
    decisions=[]
    for row in loci:
        key=row["entrez"]
        is_adam10=key=="102"
        for source in config["sources"]:
            if source=="bellenguez":
                continue
            prior=earlier[source,key]
            retrieved=qtl_payloads.get(source,{}).get(key)
            if retrieved:
                reasons=["molecular_lead_certificate_missing","overlap_and_signed_pair_LD_unverified"]
                if source=="alasoo":
                    reasons.append("ancestry_unassigned_donor")
                if is_adam10 and source=="alasoo":
                    reasons.append("AD_varying_N_on_nominal_axis")
                state="held"
            else:
                reasons=[prior["regional_status"]]
                state="unavailable"
            if is_adam10:
                reasons.append("required_AD_sentinel_palindromic")
            decisions.append({"entrez":key,"symbol":row["symbol"],"source":source,"decision":state,
                              "regional_retained_variants":retrieved["counts"]["retained"] if retrieved else "NA",
                              "reason_codes":"|".join(reasons),"production_models":0})
    for row in tsv("results/ad-myeloid-plasma/candidates.tsv"):
        if row["candidate_status"]=="complex_region_hold":
            decisions.append({"entrez":row["entrez"],"symbol":row["symbol"],"source":"all_planned_sources",
                              "decision":"not_queried_frozen_hold","regional_retained_variants":"NA",
                              "reason_codes":"frozen_complex_region_exclusion","production_models":0})
    require(len(decisions)==523 and len({(r["entrez"],r["source"]) for r in decisions})==523,
            "Frozen 512 molecular slots or 11 hold records differ")
    table(output/"published_ad_leads.tsv",lead_rows)
    table(output/"ancestry.tsv",ancestry_rows)
    table(output/"decisions.tsv",decisions)
    g["retrieval"] = sources
    g["verified_release_refs"] = refs
    g["source_evidence_sha256"]={name:digest(META/name) for name in ("bellenguez_supp.xlsx","catalogue_supp.xlsx",
                                                                       "ad_frozen_source_variants.json")}
    g["production_fits"]=0
    (output/"gate_audit.qc.json").write_text(json.dumps(g,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
