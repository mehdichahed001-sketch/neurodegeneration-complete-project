"""Read only repository inventories and bibliographic metadata for alternate pQTL sources."""
import csv
import json
from pathlib import Path
import re
import sys

from loci import digest, require


def box_folder(path):
    source=path.read_text()
    match=re.search(r'"(?:\\?/)+app-api(?:\\?/)+enduserapp(?:\\?/)+shared-folder"\s*:\s*',source)
    require(match is not None,"Box metadata not present")
    return json.JSONDecoder().raw_decode(source[match.end():])[0]


def audit(meta, table, evidence):
    interval=box_folder(meta/"interval_box.html")
    scallop=box_folder(meta/"scallop_box.html")
    fenland=json.loads((meta/"fenland_summary_inventory_sample.json").read_text())
    mapping=json.loads((meta/"fenland_metadata.json").read_text())["page"]
    require(interval["currentFolderName"]=="Somalogic" and scallop["currentFolderName"]=="SCALLOP_INF1_GWAS_summary_stats"
            and len(mapping)==1 and mapping[0]["name"]=="somamer.mapping.csv", "Publisher layout changed")
    objects=json.loads((meta/"fenland_children.json").read_text())["page"]
    require({r["id"] for r in objects}=={"syn53008640","syn51824537"},"Fenland source folders changed")
    scallop_study=json.loads((meta/"scallop_gwas_meta.json").read_text())
    # The potential alternatives deliberately have no nominal, sentinel or other association payload inputs.
    rows=[
        {"source":"INTERVAL Sun 2018","doi":"10.1038/s41586-018-0175-2","ancestry":"European","cohort_n":3301,
         "platform":"SomaLogic SOMAscan","release_inventory":"3283 SOMAmers for 2995 proteins; 22 autosomal gzip files per assay",
         "build":"GRCh37 study-era coordinates; verify exact file metadata",
         "metadata_access":"Public Box inventory and publisher-documented SOMAmer/UniProt mapping",
         "regional_access":"Chromosome files; no indexed cis access verified",
         "participant_overlap":"INTERVAL contributes to SCALLOP INF1; donor overlap between assays unverified",
         "admission":"metadata_only_not_admitted",
         "source_link":"https://www.phpc.cam.ac.uk/research/departmental-research-units/ceu/molecular-epidemiology/proteins"},
        {"source":"Fenland Pietzner 2021","doi":"10.1126/science.abj1541","ancestry":"European-descent","cohort_n":10708,
         "platform":"SomaLogic SOMAscan","release_inventory":f'{fenland.get("totalChildCount","NA")} listed Synapse items at syn51824537; 4775 protein targets in paper',
         "build":"GRCh37 reported by downstream mapping; exact nominal file build unverified",
         "metadata_access":f'{mapping[0]["id"]} v{mapping[0]["versionNumber"]}; submitter notes mapping may lack unique UniProt',
         "regional_access":"Permissioned Synapse; no indexed cis access verified",
         "participant_overlap":"Overlap with the pinned AD GWAS and two plasma releases unverified",
         "admission":"metadata_only_not_admitted","source_link":"https://www.synapse.org/Synapse:syn51761394"},
        {"source":"SCALLOP INF1 Zhao 2023","doi":"10.1038/s41590-023-01588-w","ancestry":"European","cohort_n":15150,
         "platform":"Olink Target-96 Inflammation","release_inventory":"91 analytes; Box METAL tbl.gz plus .info and .log; Catalog GCST90274758–GCST90274848",
         "build":"GRCh37 reported for native METAL output; verify per-accession metadata",
         "metadata_access":"Public Box inventory and representative GWAS Catalog study metadata",
         "regional_access":"Per-protein nominal objects; no indexed cis access verified",
         "participant_overlap":"INTERVAL is a contributing cohort; independence cannot be presumed",
         "admission":"metadata_only_not_admitted","source_link":"https://doi.org/10.1038/s41590-023-01588-w"},
    ]
    with table.open("w") as stream:
        writer=csv.DictWriter(stream,rows[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    keys=["interval_box.html","scallop_box.html","fenland_summary_inventory_sample.json",
          "fenland_metadata.json","fenland_children.json","scallop_gwas_meta.json"]
    response={"metadata_files_sha256":{key:digest(meta/key) for key in keys},
              "fenland_inventory_count":fenland.get("totalChildCount"),"fenland_mapping_object":mapping[0]["id"],
              "interval_box_folder_id":interval["currentFolderID"],"scallop_box_folder_id":scallop["currentFolderID"],
              "scallop_catalog_metadata_fields":sorted(scallop_study),
              "sources_audited":3,"sources_admitted":0,"alternative_association_payloads_read":0}
    evidence.write_text(json.dumps(response,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
