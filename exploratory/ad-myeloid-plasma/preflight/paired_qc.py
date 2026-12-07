"""Measure real nominal coverage for retrieved regions without fitting association models."""
from pathlib import Path

import pandas as pd

from loci import require

KEYS = ["chrom", "pos", "ref", "alt"]
COLUMNS = ["source","entrez","symbol","ad_eligible","qtl_eligible","shared_keys","frequency_dropped",
           "shared_freq_and_ld","shared_fraction_smaller_axis","coverage_count_pass",
           "ad_n_outside_5pct","qtl_n_outside_5pct","production_ready"]


def inspect_pairs(workspace, by_gene, qtl_data):
    if not any(qtl_data.values()):
        return pd.DataFrame(columns=COLUMNS)
    ad = pd.read_csv(workspace/"ad_cis_regions.tsv.gz",sep="\t")
    ld = pd.read_csv(workspace/"ld_orientation.tsv.gz",sep="\t",usecols=KEYS)
    rows=[]
    for source,loci in qtl_data.items():
        for gene,record in loci.items():
            locus = by_gene[gene]
            ad_locus=ad.loc[ad.chrom.eq(locus["chrom"]) & ad.pos.between(
                int(locus["grch38_start"]),int(locus["grch38_end"]))]
            qtl=pd.read_csv(workspace/source/f"{gene}.tsv.gz",sep="\t")
            require(len(qtl)==record["counts"]["retained"],"QTL row count does not match hash ledger")
            shared=qtl.merge(ad_locus,on=KEYS,validate="one_to_one",suffixes=("_qtl","_ad"))
            matched_freq=shared.loc[abs(shared.af_alt_qtl-shared.af_alt_ad).le(.15)]
            both=matched_freq.merge(ld,on=KEYS,validate="one_to_one")
            n1=both.cases+both.controls
            n2=both.n
            smaller=min(len(ad_locus),len(qtl))
            coverage=len(both)/smaller if smaller else None
            outlier=lambda n: int((abs(n-n.median())>.05*n.median()).sum())
            rows.append([source,gene,locus["symbol"],len(ad_locus),len(qtl),len(shared),
                         len(shared)-len(matched_freq),len(both),coverage,
                         bool(coverage is not None and coverage>=.8 and len(both)>=100),
                         outlier(n1),outlier(n2),False])
    return pd.DataFrame(rows,columns=COLUMNS)
