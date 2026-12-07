"""Build the same six-section manuscript as Markdown and a six-page PDF."""
from pathlib import Path
import json
from xml.sax.saxutils import escape

import matplotlib
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

ROOT = Path("results/integrated-synthesis")
TITLE = "Cell-type evidence across six neurodegeneration endpoints"
INK = "#172c3b"


def scientific(value):
    return f"{value:.3g}"


def pages(f):
    ad, hd, mol = f["ad"], f["hd"], f["molecular"]
    lead = f["basics"]["AD_bellenguez2022"]
    c = mol["candidate_counts"]
    ld = f["ld"]["primary_ad_driver"]
    first, second = f["conditional"]["positive"]
    hd_row = hd["row"]
    ht = next(r for r in f["plot_data"]["hd"] if r["analysis"] == "no_HTT_region")
    ht_block = f["ld"]["hd_ht_tss"]
    hd_gene = hd["leading_block_gene"]
    g2 = {r["trait"]:r["FDR"] for r in f["g2"]}
    ts2 = f["ts2"]
    ep = {r["endpoint"]:r for r in f["counts_table"]}
    cohort = [["Endpoint","Frozen summary-statistic release","Cohort in the admitted file"]]
    for row in f["cohorts"]:
        if row["nominal"] is not None:
            sizes = f"Nominal N {row['nominal']:,}"
        else:
            sizes = f"{row['cases']:,} cases / {row['controls']:,} controls"
            if row["proxy"]:
                sizes += f" + {row['proxy']:,} proxies"
        cohort.append([row["endpoint"], row["accession"], sizes])
    return [
        [
            ("k","INTEGRATED SCIENTIFIC SYNTHESIS"),
            ("title",TITLE),
            ("lead","Alzheimer’s disease had the strongest evidence across the frozen analyses. Brain myeloid and body or ocular myeloid profiles both carried gene-level association. Parkinson’s disease and the Huntington’s disease clinical modifier showed model-dependent results. Molecular follow-up ended at the eligibility gates."),
            ("figure",("fig1_endpoint_discoveries", 495, "Figure 1. Number of cell labels with q < 0.05 in each displayed family. The family sizes above the columns apply separately to each endpoint. The first three columns use TS2 single-cell specificity. The last four use aggregate expression properties. The colors describe counts, and each count retains its original testing family.")),
            ("h","How to read the evidence"),
            ("p","Robust refers to a pattern that recurs across the frozen specifications. Model-dependent findings cross the discovery threshold only under particular transformations, granularity, or adjustment. Null refers to a completed analysis with no discovery at its stated threshold. Unavailable evidence was held, lacked compatible inputs, or was outside the admitted scope."),
            ("p","The same GWAS-derived gene scores underlie the recurring findings. Recurrence across models and expression atlases measures sensitivity to analysis choices. Independent genetic replication remains open."),
        ],
        [
            ("k","DATA AND METHODS"),("h1","Frozen inputs and tests"),
            ("p","The endpoints are Alzheimer’s disease (AD), Parkinson’s disease (PD), amyotrophic lateral sclerosis (ALS), Lewy body dementia (LBD), sporadic frontotemporal dementia (FTD), and a Huntington’s disease (HD) clinical modifier. The first five are susceptibility endpoints. HD is CAG-adjusted age at algorithmically estimated TFC-6 among HTT expansion carriers."),
            ("table",cohort),
            ("p",f"Gene-level association used continuous MAGMA gene Z scores from the frozen EUR linkage disequilibrium (LD) model. The original primary universes contained {lead['n_genes']:,} genes for AD, PD and ALS, {f['basics']['lbd']['n_genes']:,} for LBD and HD, and {f['basics']['ftd']['n_genes']:,} for FTD. TS2 contributed {ts2['cells']:,} retained droplet cells from {ts2['donors']} donors across {ts2['labels']} labels. The HPA brain panel contributed {f['hpa_labels']} integrated profiles. Aggregate models used {f['common_genes']:,} shared genes, including {f['common_hpa_zero']} complete observed-zero HPA profiles."),
            ("p","TS2 seismic used one-sided regression of gene Z on per-cell-derived specificity. Donor-balanced specificity weighted paired donor contrasts equally. The mean-adjusted MAGMA complement accounted for LD and mean expression. Aggregate-expression MAGMA centered each gene’s transformed expression across labels, or centered fractional midranks for sensitivity, and conditioned on atlas mean expression. HPA used log-transformed normalized expression. TS2 used the mean of library-normalized per-cell log expression."),
            ("p",f"G1 agreed across {f['g1_labels']} labels to a maximum absolute specificity difference of {scientific(f['g1_delta'])}. Original G2 targets passed for T2D in β cells (q = {scientific(g2['T2D_bundled'])}) and LDL in hepatocytes (q = {scientific(g2['LDL_zenodo'])}). The aggregate workflow passed the frozen marker checks, gene-score controls and MAGMA replay checks. The archived schizophrenia control’s exact upstream SNP file, accession and ancestry subset are unresolved. Its gene-score test checked expression orientation without an LD correlation file."),
            ("p",f"Benjamini–Hochberg correction retained the frozen families. The aggregate analysis completed {f['n_aggregate_families']} endpoint × atlas × transformation families with {f['n_aggregate_rows']:,} effects. Circular-shift results remain diagnostic. The additional pooled primary adjustment applies to the extension endpoints alone."),
        ],
        [
            ("k","ROBUST ACROSS FROZEN SPECIFICATIONS"),("h1","AD enrichment concentrates in myeloid profiles"),
            ("p",f"Primary TS2 seismic found {ep['AD']['primary']} discoveries. Of these, {ad['primary_and_gp']} also passed the mean-adjusted MAGMA family and {ad['primary_and_donor']} passed donor-balanced seismic. All {ad['primary_apoe_retained']} retained q < 0.05 after the frozen APOE-region exclusion. {ad['perfect_scheduled_lodo']} passed in every one of the {ad['scheduled_lodo_slots']} scheduled donor omissions. The scheduled grid includes a no-op from a donor who did not contribute to the primary atlas."),
            ("p",f"Intermediate monocytes led the primary analysis (β = {lead['beta']:.3f}, SE = {lead['se']:.3f}, p = {scientific(lead['p'])}, q = {scientific(lead['fdr'])}, R² = {lead['r2']:.4f}). Its largest single-block deletion shifted β by {ld['standardized_change']:.2f} full-model SEs and removed {ld['genes_removed']} genes in a chromosome {ld['chr']} block outside the frozen APOE region. Large fitted associations can remain sensitive to other local gene sets."),
            ("figure",("fig2_ad_myeloid", 488, "Figure 2. Prespecified AD myeloid contexts in aggregate-expression MAGMA. Standardized coefficients are displayed on the same scale for readability. Filled markers indicate q < 0.05 in the relevant family. The panels compare expression contexts descriptively.")),
            ("p",f"{ad['ad_hpa_both']} HPA labels and {ad['ad_ts2_both']} TS2 labels passed under both expression transformations within their own atlas. In the {f['conditional']['slots']}-contrast conditional MAGMA family, intermediate monocyte given macrophage had q = {first['q']:.4f} (reciprocal q = {first['reciprocal_q']:.3f}). Monocyte given myeloid dendritic cell had q = {second['q']:.4f} (reciprocal q = {second['reciprocal_q']:.3f}). The maximum raw variance inflation factor was {f['conditional']['max_vif']:.2f}. These are conditional contrasts among correlated profiles."),
        ],
        [
            ("k","MODEL-DEPENDENT AND NULL EVIDENCE"),("h1","PD and HD signals vary with specification"),
            ("p",f"PD had {ep['PD']['primary']} primary seismic discoveries and {ep['PD']['gene_property']} in the original LD-aware complement. The TS2 centered aggregate family found {ep['PD']['ts2_centered']}, including retinal blood vessel endothelial cells. All {f['pd']['ts2_discoveries_retaining_positive']} retained a positive coefficient under the rank transformation, where {ep['PD']['ts2_rank']} passed FDR. Both HPA families had zero discoveries."),
            ("figure",("fig3_model_sensitivity", 499, "Figure 3. A. HD type I pneumocyte q-values across frozen models and families. The dashed line marks 0.05. B. Centered and rank standardized coefficients for PD labels selected by the centered TS2 family. Each connected pair refers to one label. The rank comparisons are descriptive in this selected panel.")),
            ("p",f"The HD type I pneumocyte association passed in primary seismic (q = {hd_row['primary_q']:.4f}), donor-balanced seismic (q = {hd_row['donor_q']:.4f}) and after the HTT-region mask (q = {ht['fdr']:.4f}). It missed the pooled extension threshold (q = {hd_row['extension_pooled_primary_q']:.3f}), mean-adjusted MAGMA (q = {hd_row['gp_q']:.3f}) and both TS2 aggregate thresholds. It passed in {hd['lodo']['retained_fdr']} of {hd['lodo']['planned_donors']} scheduled omissions, or {hd['non_noop']} of {hd['lodo']['planned_donors']-1} after excluding the no-op. The narrower HTT TSS block deletion shifted β by {ht_block['standardized_change']:.3f} full-model SEs. {hd_gene['symbol']} had the largest published DFBETAS ({hd_gene['published_primary_dfbetas']:.3f}) among genes in the most influential deleted block."),
            ("p",f"ALS, LBD and FTD had zero discoveries in primary seismic, donor-balanced seismic and the original mean-adjusted complement. LBD had {ep['LBD']['ts2_rank']} TS2 rank-only aggregate discoveries. Other frozen sensitivities also gave isolated findings, including ALS at fine granularity and FTD using Spearman. These results warrant a model-specific reading. TS2 lacks brain and spinal cord, and the HPA release lacked a verified spinal motor-neuron label."),
        ],
        [
            ("k","UNAVAILABLE MOLECULAR EVIDENCE"),("h1","Eligibility gates prevented colocalization"),
            ("p",f"The frozen AD registry selected {c['selected']} of {c['frozen_gene_list']} genes for follow-up. {c['complex_region_hold']} were held by the complex-region exclusions and stayed outside retrieval. The remaining {c['primary_eligible']} genes entered the source-eligibility audit."),
            ("figure",("fig4_molecular_coverage", 496, "Figure 4. The upper bar counts genes, and the lower bar counts candidate–source decisions for eligible genes. The bars have separate denominators. A held pair has a regional payload and unresolved eligibility criteria. Absent or disqualified inputs are counted as unavailable.")),
            ("p",f"ADAM10–Alasoo was the held pair. Preliminary harmonization produced {mol['matched_adam10']:,} matched, frequency-compatible, LD-orientable variants. The published AD lead {mol['adam10_lead']} was excluded by the frozen palindromic-allele rule. The final ancestry metadata assigned {mol['alasoo_eur']} of {mol['alasoo_n']} donors to EUR. The AD nominal SNP sample-size screen found {mol['n_outlier']['rsid']} at N = {mol['n_outlier']['n_ad']:,} against a median of {mol['ad_nominal_median']:,}. The molecular lead inventory remained incomplete, and pair-specific signed LD and overlap were unresolved."),
            ("p",f"Assay metadata identified {mol['assay_counts']['ukb_ppp']} UKB-PPP and {mol['assay_counts']['decode']} deCODE primary assay slots. Metadata review covered INTERVAL, Fenland and SCALLOP INF1. Their admission remained unapproved. The {mol['prod']} production fits in the final audit mean molecular support for biomarker prioritization is unavailable. Ataxias and 5q SMA were also outside the admitted phenotype scope, independent of the molecular audit."),
        ],
        [
            ("k","INTERPRETATION AND REPRODUCIBILITY"),("h1","What the released evidence can support"),
            ("p","The AD results support enrichment in myeloid expression profiles across the sampled brain and body or ocular contexts. HPA microglia, HPA macrophages and monocytes, and TS2 body or ocular labels describe distinct expression contexts. The TS2 “microglial cell” annotation is ocular. The analysis does not establish cell-type causality, distinguish a shared from a cell-specific molecular mechanism, or establish plasma biomarker utility."),
            ("p","The HPA release combines brain datasets and regions into aggregate profiles with no per-cell detection fractions or donor-resolved variability for this analysis. TS2 and HPA expression summaries measure different quantities. Correlated labels, repeated use of GWAS scores, LD, restricted atlas coverage, cohort composition and unequal GWAS power limit both cross-atlas and cross-endpoint interpretation. Public PD statistics exclude 23andMe. AD and PD include proxy cases."),
            ("p",f"The release replay recalculates the report, figures and numerical checks from saved outputs. It includes {f['n_anchor_rows']+f['n_extension_rows']:,} historical association rows across the original and extension files, all aggregate effects, and the {f['n_evidence_atlas']:,}-row evidence atlas ({f['n_ts2_historical']} TS2 plus {f['n_hpa_only']} HPA). Full p-values, adjusted values, coefficients and their model definitions remain in their native tables. The reproducibility archive includes the protocols, gates, provenance and complete Git history."),
            ("p","The numerical verifier independently recomputes the reported BH adjustments, reconciles aggregate effects with saved MAGMA output, and traces manuscript and figure values to frozen records. The replay starts from saved outputs. Full raw GWAS, expression atlas and genotype inputs are governed by their original access terms and are acquired separately for a raw-input replay."),
            ("h","Release references"),
            ("ref",("Lai et al., seismic method and data archive", "https://doi.org/10.1038/s41467-025-63753-z")),
            ("ref",("Tabula Sapiens 2.0 atlas release", "https://doi.org/10.6084/m9.figshare.27921984")),
            ("ref",("Human Protein Atlas brain expression panel", "https://www.proteinatlas.org/humanproteome/single+cell/brain")),
            ("ref",("MAGMA documentation", "https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf")),
            ("p","The package index locates each frozen release, the cohort accessions, molecular decision rows and complete evidence tables."),
        ],
    ]


def markdown(content):
    out = []
    for blocks in content:
        for kind, value in blocks:
            if kind in {"title","h1","h"}:
                out.append("#" * {"title":1,"h1":2,"h":3}[kind] + " " + value)
            elif kind == "k":
                continue
            elif kind == "figure":
                stem, _, caption = value
                out.append(f"![{caption}](figures/{stem}.png)\n\n{caption}")
            elif kind == "table":
                lines = ["| " + " | ".join(cells) + " |" for cells in value]
                lines.insert(1,"| " + " | ".join(["---"] * len(value[0])) + " |")
                out.append("\n".join(lines))
            elif kind == "ref":
                out.append(f"[{value[0]}]({value[1]})")
            else:
                out.append(value)
    return "\n\n".join(out) + "\n"


def pdf(content):
    font_dir = Path(matplotlib.get_data_path()) / "fonts/ttf"
    for name, spec in [("Body","DejaVuSans.ttf"),("Bold","DejaVuSans-Bold.ttf")]:
        pdfmetrics.registerFont(TTFont(name, str(font_dir / spec)))
    def style(name, size, leading, after, font="Body", color=INK):
        return ParagraphStyle(name, fontName=font, fontSize=size, leading=leading,
                              textColor=colors.HexColor(color), spaceAfter=after, alignment=TA_LEFT)
    s = {"k": style("k",8,11,10,"Bold","#21648a"),
         "title": style("title",25,29,14,"Bold"),
         "h1": style("h1",19,24,12,"Bold"),"h": style("h",12,16,5,"Bold"),
         "lead": style("lead",11.4,17,12),"p": style("p",10.2,15.3,10),
         "caption": style("caption",8.2,11.4,12,color="#455865"),
         "cell": style("cell",8.2,12,0),"cellheader": style("cellheader",8.2,12,0,"Bold"),
         "ref": style("ref",9,13,6,color="#21648a")}
    output = SimpleDocTemplate(str(ROOT / "synthesis.pdf"), pagesize=(612,792),
                               leftMargin=53,rightMargin=53,topMargin=50,bottomMargin=49,
                               title=TITLE,author="Neurodegeneration cell-type enrichment project", invariant=True)
    def footer(canvas, doc):
        canvas.setStrokeColor(colors.HexColor("#cccfd2"))
        canvas.line(53,37,559,37)
        canvas.setFont("Body",8)
        canvas.setFillColor(colors.HexColor("#455865"))
        canvas.drawString(53,24,"Frozen evidence synthesis")
        canvas.drawRightString(559,24,str(doc.page))
    story = []
    for i, blocks in enumerate(content):
        if i: story.append(PageBreak())
        for kind, value in blocks:
            if kind == "figure":
                stem, width, caption = value
                img = Image(str(ROOT / "figures" / (stem + ".png")))
                img.drawHeight = width * img.imageHeight / img.imageWidth
                img.drawWidth = width
                story.extend([img,Paragraph(escape(caption),s["caption"])])
            elif kind == "table":
                cells = [[Paragraph(escape(v),s["cellheader" if i == 0 else "cell"]) for v in row]
                         for i,row in enumerate(value)]
                tab = Table(cells,colWidths=[69,140,285],hAlign="LEFT")
                tab.setStyle(TableStyle([
                    ("BACKGROUND",(0,0),(-1,0),colors.HexColor("#e8f0f4")),
                    ("LINEBELOW",(0,0),(-1,0),.6,colors.HexColor("#7292a4")),
                    ("VALIGN",(0,0),(-1,-1),"TOP"),
                    ("ROWBACKGROUNDS",(0,1),(-1,-1),[colors.white,colors.HexColor("#f5f7f8")]),
                    ("BOTTOMPADDING",(0,0),(-1,-1),5),("TOPPADDING",(0,0),(-1,-1),5),
                ]))
                story.extend([tab, Spacer(1,12)])
            elif kind == "ref":
                story.append(Paragraph(f'<a href="{escape(value[1])}">{escape(value[0])}</a>',s["ref"]))
            else:
                story.append(Paragraph(escape(value),s[kind]))
    output.build(story,onFirstPage=footer,onLaterPages=footer)


def main():
    assert json.loads((ROOT / "verification.json").read_text())["status"] == "pass"
    content = pages(json.loads((ROOT / "facts.json").read_text()))
    (ROOT / "synthesis.md").write_text(markdown(content))
    pdf(content)


if __name__ == "__main__":
    main()
