"""Render the supporting cross-atlas and exploratory analyses as Markdown and PDF."""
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
TITLE = "Myeloid expression across brain and body atlases"
INK = "#172c3b"


def scientific(value):
    return f"{value:.3g}"


def pages(f):
    ad, hd, mol = f["ad"], f["hd"], f["molecular"]
    lead = f["basics"]["AD_bellenguez2022"]
    ld = f["ld"]["primary_ad_driver"]
    first, second = f["conditional"]["positive"]
    hd_row = hd["row"]
    ht = next(r for r in f["plot_data"]["hd"] if r["analysis"] == "no_HTT_region")
    g2 = {r["trait"]:r["FDR"] for r in f["g2"]}
    ts2 = f["ts2"]
    ep = {r["endpoint"]:r for r in f["counts_table"]}
    cohort = [["Endpoint","GWAS accession","Study cohort"]]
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
            ("k","SUPPORTING ANALYSES"), ("title",TITLE),
            ("lead","Genes with stronger Alzheimer’s disease associations had higher expression in two brain myeloid profiles and two peripheral myeloid profiles. Both atlases were tested against the same GWAS, so agreement across tissues still requires replication in an independent genetic cohort."),
            ("figure",("fig2_ad_myeloid", 495, "Figure 1. Expression enrichment for Alzheimer’s disease (AD). Each point is the native MAGMA slope, with a pointwise approximate 95% confidence interval (β ± 1.96 SE). Each panel has its own horizontal scale. All eight displayed tests passed the FDR threshold in their respective families.")),
            ("h","What the two atlases measure"),
            ("p","The Human Protein Atlas (HPA) summarizes expression across brain datasets and regions. Tabula Sapiens 2.0 (TS2) contributes mean per-cell log expression for body and ocular tissues. Each model uses the same AD gene scores and adjusts for mean expression within its own atlas. The left column uses centered log expression and the right uses centered fractional ranks."),
            ("p","The two cell labels per atlas were selected to examine a myeloid hypothesis. Positive slopes in both panels support follow-up on shared genes. The slope magnitudes depend on the expression scales and the sampled cell populations."),
        ],
        [
            ("k","STUDY DESIGN"), ("h1","Endpoints, genes and tests"),
            ("p","The original study examined susceptibility to Alzheimer’s disease (AD), Parkinson’s disease (PD) and amyotrophic lateral sclerosis (ALS). After those results were available, the exploration added Lewy body dementia (LBD), sporadic frontotemporal dementia (FTD) and a Huntington’s disease (HD) modifier. The HD phenotype is CAG-adjusted age at an estimated Total Functional Capacity score of 6 among HTT expansion carriers."),
            ("table",cohort),
            ("p",f"The three primary analyses used {lead['n_genes']:,} gene scores. The extension retained {f['basics']['lbd']['n_genes']:,} each for LBD and HD, and {f['basics']['ftd']['n_genes']:,} for FTD. Of 24 released TS2 donors, {ts2['donors']} contributed {ts2['cells']:,} cells to the {ts2['labels']} primary groups. The HPA comparison used {f['hpa_labels']} brain expression profiles and {f['common_genes']:,} genes shared with TS2."),
            ("p","The primary TS2 analysis regressed MAGMA gene scores on single-cell expression specificity. Sensitivities gave donors equal weight or used an LD-aware MAGMA regression with mean expression as a covariate. The aggregate-expression comparisons used gene expression centered across labels within each atlas and repeated the test with centered fractional ranks."),
            ("p",f"Streamed specificity agreed with the seismic package across {f['g1_labels']} tested labels (maximum absolute difference {scientific(f['g1_delta'])}). The expected pancreatic β-cell association for type 2 diabetes (q = {scientific(g2['T2D_bundled'])}) and hepatocyte association for LDL cholesterol (q = {scientific(g2['LDL_zenodo'])}) both passed."),
            ("p","Benjamini–Hochberg adjustment was applied within each original test family. The pooled extension check includes all 441 primary cell-type tests across the three additional endpoints. HPA and TS2 aggregate-expression tests were adjusted separately for each atlas, phenotype and expression transformation."),
        ],
        [
            ("k","ALZHEIMER’S DISEASE"), ("h1","How stable is the myeloid association?"),
            ("p",f"Intermediate monocytes led the primary TS2 analysis (β = {lead['beta']:.3f}, SE = {lead['se']:.3f}, q = {scientific(lead['fdr'])}, R² = {lead['r2']:.4f}). Specificity explained about {100 * lead['r2']:.1f}% of variation in gene-level scores. Of {ep['AD']['primary']} AD discoveries, {ad['primary_and_gp']} also passed LD-aware MAGMA and {ad['primary_and_donor']} passed donor-balanced seismic. All {ad['primary_apoe_retained']} persisted after exclusion of the APOE region."),
            ("p",f"{ad['perfect_scheduled_lodo']} remained significant in all {ts2['donors']} informative donor omissions. TSP13 contributed no eligible cells. For intermediate monocytes, the largest single-block deletion removed {ld['genes_removed']} chromosome {ld['chr']} genes outside the APOE region and shifted the slope by {abs(ld['standardized_change']):.2f} full-model SEs."),
            ("figure",("fig1_endpoint_discoveries", 495, "Figure 2. Discoveries / cell types tested at q < 0.05 within each endpoint and model. The rule divides the original three endpoints from the three extension endpoints. Test families contain 48 HPA profiles or 147 TS2 labels. For PD, 15 TS2 labels passed in the centered model and zero passed in the rank model. Across the pooled 441 extension tests there were zero discoveries.")),
            ("p",f"{ad['ad_hpa_both']} HPA labels and {ad['ad_ts2_both']} TS2 labels passed under both aggregate expression transformations. In {f['conditional']['slots']} conditional MAGMA contrasts, intermediate monocyte given macrophage had q = {first['q']:.4f} (reciprocal q = {first['reciprocal_q']:.3f}). Monocyte given myeloid dendritic cell had q = {second['q']:.4f} (reciprocal q = {second['reciprocal_q']:.3f}). These overlapping expression profiles make attribution to a single myeloid cell type uncertain."),
        ],
        [
            ("k","SENSITIVITY AND EXPLORATION"), ("h1","PD depends on expression scaling"),
            ("p",f"PD had {ep['PD']['primary']} primary TS2 discoveries. The centered TS2 aggregate-expression model yielded {ep['PD']['ts2_centered']}, including retinal blood vessel endothelial cells. All {f['pd']['ts2_discoveries_retaining_positive']} retained a positive slope after rank transformation, but none passed FDR. Both HPA models yielded zero discoveries."),
            ("figure",("fig3_model_sensitivity", 495, "Figure 3. Left, adjusted p-values for the exploratory HD modifier association with type I pneumocytes. The dashed line marks q = 0.05. Right, standardized aggregate-expression slopes for the 15 PD labels selected in the centered TS2 model. Rank-model estimates are shown for those same labels.")),
            ("p",f"The pooled extension yielded zero discoveries for LBD, FTD or the HD modifier. The leading HD type I pneumocyte had q = {hd_row['extension_pooled_primary_q']:.3f} across 441 tests, q = {hd_row['primary_q']:.4f} within HD and q = {hd_row['gp_q']:.3f} in the LD-aware model. Its within-HD association persisted after excluding the HTT region (q = {ht['fdr']:.4f}). The phenotype measures timing of decline in carriers."),
            ("p","TS2 lacks brain and spinal cord tissue. The public PD GWAS excludes 23andMe, AD and PD include proxy cases, and the HPA brain expression panel lacks donor-resolved specificity. These limits matter when comparing endpoints and atlases."),
            ("p",f"A plasma-protein follow-up screened {mol['held'] + mol['unavailable']} candidate–source pairs. None qualified for a colocalization fit."),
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
        canvas.drawString(53,24,"Supporting analyses · Neurodegeneration cell-type enrichment")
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
    (ROOT / "synthesis.md").write_text(markdown(content), encoding="utf-8")
    pdf(content)


if __name__ == "__main__":
    main()
