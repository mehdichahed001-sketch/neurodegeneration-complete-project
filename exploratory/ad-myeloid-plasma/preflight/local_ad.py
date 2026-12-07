"""Validate frozen AD signed effects and retain only selected cis-window rows."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from harmonize import finite, normalize, register
from loci import require, tsv
from reference import RegionalReference, windows

FIELDS = ["hm_chrom","hm_pos","hm_variant_id","hm_effect_allele","hm_other_allele",
          "hm_beta","hm_effect_allele_frequency","standard_error","n_cas","n_con","p_value"]
MD5 = "e2c8be73b5aa7698c5e8878ae607fe85"


def run(locus_path, reference_path, src, out, counts_path, qc):
    with src.open("rb") as file:
        require(hashlib.file_digest(file,"md5").hexdigest() == MD5,"AD input MD5 differs")
    genes = tsv(locus_path)
    reference = RegionalReference(reference_path)
    union = windows(genes)
    observed, rejected, counts = {},set(),Counter()
    for frame in pd.read_csv(src,sep="\t",usecols=FIELDS,dtype=str,keep_default_na=False,chunksize=240000):
        counts["scanned_source_rows"] += len(frame)
        pos = pd.to_numeric(frame.hm_pos,errors="coerce").to_numpy()
        chrom = frame.hm_chrom.to_numpy()
        mask = np.zeros(len(chrom),dtype=bool)
        for label, regions in union.items():
            eligible = chrom == label[3:]
            for first,last in regions:
                mask |= eligible & (pos>first) & (pos<=last)
        counts["in_scope_rows"] += int(mask.sum())
        for row in frame.loc[mask].itertuples(index=False):
            label,pos1 = "chr"+row.hm_chrom,int(row.hm_pos)
            af = finite(row.hm_effect_allele_frequency)
            base = reference.get(label,pos1)
            value, reason = normalize(row.hm_effect_allele,row.hm_other_allele,finite(row.hm_beta),
                                      finite(row.standard_error),af,base)
            if value is None:
                counts[reason] += 1
                continue
            if af is None:
                counts["missing_frequency"] += 1
                continue
            ref,alt,beta,se,frequency = value
            if row.hm_variant_id != f"{row.hm_chrom}_{pos1}_{ref}_{alt}":
                counts["normalized_id_mismatch"] += 1
                continue
            case,control = finite(row.n_cas),finite(row.n_con)
            p = finite(row.p_value)
            if not (case and control and case>0 and control>0 and p is not None and 0<=p<=1):
                counts["invalid_sample_size_or_p"] += 1
                continue
            counts[f"accepted_{reason}"] += 1
            register(observed,rejected,(label,pos1,ref,alt),
                     (beta,se,frequency,int(case),int(control),p),counts)
    records = [(chrom,pos,ref,alt,*value) for (chrom,pos,ref,alt),value in sorted(observed.items())]
    stats = pd.DataFrame(records,columns=["chrom","pos","ref","alt","beta_alt","se","af_alt","cases","controls","p"])
    counts["retained_unique"] = len(stats)
    scoped = []
    for gene in genes:
        f = stats.loc[stats.chrom.eq(gene["chrom"]) & stats.pos.between(int(gene["grch38_start"]),int(gene["grch38_end"]))]
        n = f.cases+f.controls
        median = float(n.median()) if len(n) else None
        scoped.append({"entrez":gene["entrez"],"variants_retained":len(f),"N_min":n.min(),"N_median":median,
                       "N_max":n.max(),"N_outside_5pct_median":int(n.sub(median).abs().gt(.05*median).sum()) if len(n) else 0})
    out.parent.mkdir(parents=True,exist_ok=True)
    counts_path.parent.mkdir(parents=True,exist_ok=True)
    qc.parent.mkdir(parents=True,exist_ok=True)
    stats.to_csv(out,sep="\t",index=False,compression={"method":"gzip","mtime":0})
    pd.DataFrame(scoped).to_csv(counts_path,sep="\t",index=False)
    counts["eligible_loci"] = len(genes)
    counts["loci_with_retained_rows"] = sum(r["variants_retained"] > 0 for r in scoped)
    technical = sum(counts[k] for k in ("ref_mismatch","normalized_id_mismatch","invalid_effect",
                                       "missing_frequency","invalid_sample_size_or_p","conflict_rows"))
    technical_denominator = technical + len(stats) + counts["concordant_alias"]
    evidence = {"counts":dict(counts),"technical_filtered_rows":technical,
                "technical_denominator_after_prespecified_variant_eligibility":technical_denominator,
                "technical_loss_fraction":technical/max(1,technical_denominator),
                "passed":technical/max(1,technical_denominator)<=.2,"source_md5":MD5}
    qc.write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    run(*map(Path,sys.argv[1:]))
