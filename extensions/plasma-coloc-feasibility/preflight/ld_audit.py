"""Verify the frozen external LD donor axis and regional AD allele coverage."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import sys

import pandas as pd

from loci import REVERSE, digest, lifts, require
from harmonize import COMPLEMENT

PANEL = Path("data/ad-molecular-preflight/meta/phase3.panel")
REF = Path("ref/g1000_eur")


def run(variants,output,qc,orientation):
    with PANEL.open() as stream:
        phase = {r["sample"]:r["pop"] for r in csv.DictReader(stream,delimiter="\t") if r["super_pop"]=="EUR"}
    fam = Path(f"{REF}.fam")
    ids = [line.split()[1] for line in fam.read_text().splitlines()]
    require(len(ids)==len(phase)==503 and set(ids)==set(phase),"LD sample ancestry differs from IGSR phase 3 EUR")
    a = pd.read_csv(variants,sep="\t",usecols=["chrom","pos","ref","alt"])
    positions = list(a[["chrom","pos"]].drop_duplicates().itertuples(index=False,name=None))
    coordinate = {key:(chrom,int(pos)) for key,(chrom,pos) in enumerate(positions)}
    bed = [(chrom,pos-1,pos,str(key),0,"+") for key,(chrom,pos) in coordinate.items()]
    mapped = lifts(bed,REVERSE)
    expected = {}
    for key, (chrom,pos) in coordinate.items():
        hits=mapped.get(str(key),[])
        if len(hits)==1 and hits[0][0]==chrom and hits[0][2]==hits[0][1]+1:
            expected[(chrom,pos)] = (hits[0][0].removeprefix("chr"),hits[0][2],hits[0][3])
    keys={(chr37,pos37) for chr37,pos37,_ in expected.values()}
    refs={}
    with Path(f"{REF}.bim").open() as stream:
        for line in stream:
            chrom,_,_,pos,alt,ref=line.split()
            k=chrom,int(pos)
            if k in keys:
                refs.setdefault(k,[]).append((alt,ref))
    counts=Counter()
    aligned=[]
    for v in a.itertuples(index=False):
        counts["ad_variants"]+=1
        locus = expected.get((v.chrom,v.pos))
        if locus is None:
            counts["no_unique_same_chr_lift"]+=1
            continue
        chr37,pos37,strand=locus
        ref,alt = (v.ref,v.alt) if strand=="+" else (v.ref.translate(COMPLEMENT),v.alt.translate(COMPLEMENT))
        pairs=refs.get((chr37,pos37),set())
        oriented=[(x,y) for x,y in pairs if {x,y}=={ref,alt}]
        if len(oriented)!=1:
            counts["no_unique_allele_orientation"]+=1
        else:
            a1,_=next(iter(oriented))
            counts["matched"]+=1
            counts["BIM_A1_matches_hg38_ALT"]+=int(a1==alt)
            aligned.append((v.chrom,v.pos,v.ref,v.alt,chr37,pos37,1 if a1==alt else -1))
    require(counts["matched"]<=len(a) and counts["matched"]+counts["no_unique_allele_orientation"]
            +counts["no_unique_same_chr_lift"]==len(a),"LD matching counts disagree")
    with orientation.open("wb") as handle, gzip.GzipFile(fileobj=handle,filename="",mode="wb",mtime=0) as stream:
        stream.write(b"chrom\tpos\tref\talt\tchr37\tpos37\talt_sign_relative_to_bim_a1\n")
        for row in aligned:
            stream.write(("\t".join(map(str,row))+"\n").encode())
    result={"orientation_sha256":digest(orientation),"ld_role":"provisional_external_only","sample_populations":dict(Counter(phase[key] for key in ids)),
            "IGSR_panel_sha256":digest(PANEL),"reference_sha256":{suffix:digest(Path(f"{REF}.{suffix}"))
                                                                for suffix in ("bed","bim","fam")},
            "coverage_counts":dict(counts),"fraction_AD_eligible_matching_LD":counts["matched"]/max(1,len(a)),
            "molecular_pair_LD_ready":False}
    text=json.dumps(result,sort_keys=True,indent=2)+"\n"
    output.write_text(text)
    qc.write_text(text)


if __name__ == "__main__":
    run(*map(Path,sys.argv[1:]))
