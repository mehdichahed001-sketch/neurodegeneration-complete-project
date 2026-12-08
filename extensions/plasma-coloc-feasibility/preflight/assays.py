"""Match publisher assay annotations to versioned EUR objects without QTL values."""
import csv
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

from loci import digest, require, tsv
from synthetic import assay_targets

NS = {"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def st3(path):
    with ZipFile(path) as archive:
        members = archive.namelist()
        require("xl/worksheets/sheet4.xml" in members,"UKB ST3 annotation absent")
        strings=["".join(s.itertext()) for s in ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet=ElementTree.fromstring(archive.read("xl/worksheets/sheet4.xml"))
    rows=[]
    for row in sheet.findall(".//m:row",NS):
        rows.append({re.match(r"[A-Z]+",c.get("r"))[0]:strings[int(v.text)] if c.get("t")=="s" else v.text
                     for c in row.findall("m:c",NS) if (v:=c.find("m:v",NS)) is not None})
    require(rows[0].get("A","").startswith("ST3. Details of proteins") and
            any(r.get("B")=="Olink ID" and r.get("F")=="UniProt" for r in rows),"Wrong UKB annotation sheet")
    return rows


def main(locus_path,meta,result,qc):
    genes=tsv(locus_path)
    require(len(genes)==64 and len({r["entrez"] for r in genes})==64,"Candidate scope changed")
    genes_by_symbol={r["symbol"]:r for r in genes}
    genes_by_id={r["entrez"]:r for r in genes}
    inventory_path=meta/"ukb_inventory.json"
    inventory=json.loads(inventory_path.read_text())
    require(len(inventory)==len({row["id"] for row in inventory})==2940,"UKB inventory changed")
    ukb_map={}
    for row in inventory:
        match=re.fullmatch(r"(.+)_([^_]+)_(OID[0-9]+)_v1_(.+)\.tar",row["name"])
        if match:
            key=(match[3],match[2])
            require(key not in ukb_map,"Ambiguous UKB OID plus UniProt")
            ukb_map[key]=row
    uniprot=sorted(meta.glob("uniprot_*.tsv"))
    reviewed={}
    for path in uniprot:
        for row in tsv(path):
            if row["Reviewed"]=="reviewed":
                reviewed[row["Entry"]]={v.strip() for v in row["GeneID"].split(";") if v.strip()}
    source_files=[inventory_path,meta/"ukb_supp.xlsx",meta/"decode_sheet_0.json",*uniprot]
    olink_rows=st3(source_files[1])
    decode=json.loads(source_files[2].read_text())["rows"]
    require(decode[1]["A"]=="SeqId" and decode[1]["J"]=="Ensembl.Gene.ID"
            and decode[1]["K"]=="Entrez.Gene.ID","Wrong deCODE annotation sheet")
    olink={}
    for row in olink_rows:
        gene,oid,entry = genes_by_symbol.get(row.get("E")),row.get("B"),row.get("F")
        if gene and oid and entry:
            info=ukb_map.get((oid,entry))
            if info is not None and reviewed.get(entry)=={gene["entrez"]}:
                require(oid not in olink and row["G"]==gene["chrom"][3:],"Olink gene assignment differs")
                olink[oid]=(gene["entrez"],entry,info["id"],info["versionNumber"],info["name"])
    somascan={}
    for row in decode[2:]:
        gene=genes_by_id.get(row.get("K"))
        oid,entry=row.get("A"),row.get("G")
        if (gene and oid and entry and row.get("F")=="Yes" and row.get("H")=="human"
                and reviewed.get(entry)=={gene["entrez"]} and row.get("J")==gene["stable_ensembl"]):
            require(oid not in somascan,"deCODE aptamer ID not unique")
            somascan[oid]=(gene["entrez"],entry,"","","")
    records=[]
    for source,catalogue in [("ukb_ppp",olink),("decode",somascan)]:
        matched=assay_targets([(oid,r[0],r[1]) for oid,r in catalogue.items()],reviewed)
        for gene in genes:
            assays=matched.get(gene["entrez"],[])
            for i,(oid,entry) in enumerate(assays or [("","")]):
                _,_,object_id,version,filename=catalogue.get(oid,("", "", "", "", ""))
                records.append({"source":source,"entrez":gene["entrez"],"symbol":gene["symbol"],"assay_id":oid,
                                "reviewed_uniprot":entry,"assay_role":"primary" if oid and i==0 else
                                "sensitivity" if oid else "no_eligible_assay_from_metadata",
                                "object_id":object_id,"object_version":version,"filename":filename})
    with result.open("w") as handle:
        writer=csv.DictWriter(handle,records[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows({key: value if value != '' else 'NA' for key, value in row.items()} for row in records)
    d={"eligible_genes":len(genes),"primary_assays":{source:sum(r["source"]==source and r["assay_role"]=="primary"
          for r in records) for source in ("ukb_ppp","decode")},
       "additional_assays":{source:sum(r["source"]==source and r["assay_role"]=="sensitivity"
          for r in records) for source in ("ukb_ppp","decode")},
       "input_sha256":{str(p):digest(p) for p in source_files},"mapping_output_sha256":digest(result)}
    qc.write_text(json.dumps(d,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
