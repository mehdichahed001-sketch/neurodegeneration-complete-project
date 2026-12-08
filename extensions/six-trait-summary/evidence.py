"""Extract report values and figure inputs solely from frozen result artifacts."""
import json
from pathlib import Path

import pandas as pd

OUT=Path("results/integrated-synthesis")
TRAITS={
    "AD_bellenguez2022":"AD","PD_nalls2019":"PD","ALS_vanrheenen2021_EUR":"ALS",
    "lbd":"LBD","ftd":"FTD","hd":"HD modifier",
}
ANCHOR=tuple(TRAITS)[:3]
CENTRAL=Path("results/central-peripheral")
AUDIT=Path("results/scientific-enhancement-audit")
EXT=Path("results/gwas-extension")
Q=Path("results/qc")
MG=Path("results/ad-molecular-gates")
ATLAS=Path("results/central-peripheral-audit/evidence_atlas.tsv")
FAMILIES=("primary","gene_property","donor_balanced","hpa_centered","hpa_rank","ts2_centered","ts2_rank")
ALPHA=.05


def read(file):
    return pd.read_csv(file,sep="\t",float_precision="round_trip")


def load(file):
    return json.loads(Path(file).read_text())


def rows(x):
    return json.loads(x.to_json(orient="records",double_precision=15))


def one(x):
    if len(x)!=1:
        raise ValueError("Expected exactly one frozen row")
    return rows(x)[0]


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    first=read("results/associations.tsv.gz")
    ext=read(EXT/"associations.tsv.gz")
    x=pd.concat([first,ext],ignore_index=True)
    primary=x.loc[x.spec_variant.eq("primary") & x.analysis.eq("primary")]
    cp=read(CENTRAL/"effects.tsv")
    cf=read(CENTRAL/"families.tsv")
    ext_primary=read(EXT/"primary.tsv")
    atlas=read(ATLAS)
    local=atlas.loc[atlas.atlas.eq("ts2_body_ocular")]
    qcs=load(Q/"g1_passed.json")
    g2=read(Q/"control_associations.tsv")
    targets={"T2D_bundled":"type b pancreatic cell","LDL_zenodo":"hepatocyte"}
    row_mask=g2.apply(lambda r:r.cell_type==targets[r.trait],axis=1)
    cnd=read(AUDIT/"conditional_reciprocals.tsv")
    drivers=read(AUDIT/"ld_drivers.tsv")
    driver_genes=read(AUDIT/"ld_driver_genes.tsv")
    intake=load("exploratory/central-peripheral/intake.qc.json")
    adm=load("exploratory/gwas-extension/admission_manifest.json")
    admissions=read("config/inputs.tsv").set_index("key")
    sch=read("results/central-peripheral-audit/control_provenance.tsv")
    mol=load(MG/"gate_audit.qc.json")
    decisions=read(MG/"decisions.tsv")
    pre=load("results/ad-molecular-preflight/preflight.qc.json")
    registry=load("results/ad-myeloid-plasma/candidate_freeze.json")
    hg_axes=read("exploratory/central-peripheral/common_genes.tsv")
    basic={}
    cohorts=[]
    display_counts=[]
    for code,label in TRAITS.items():
        original=primary.loc[primary.trait.eq(code)]
        top=one(original.nsmallest(1,"p")[["cell_type","beta","se","p","fdr","r2","n_genes"]])
        # The evidence matrix preserves the existing model-specific values for the same TS2 labels.
        subset=local.loc[local.trait.eq(code)]
        counts={"primary":int(original.fdr.lt(ALPHA).sum()),
                "gene_property":int(subset.gp_q.lt(ALPHA).sum()),
                "donor_balanced":int(subset.donor_q.lt(ALPHA).sum())}
        slots={k:len(original) for k in counts}
        for column,panel,predictor in (("hpa_centered","hpa_brain","primary"),("hpa_rank","hpa_brain","rank_sensitivity"),
                                      ("ts2_centered","ts2_body_ocular","primary"),("ts2_rank","ts2_body_ocular","rank_sensitivity")):
            row=one(cf.loc[cf.endpoint.eq(code)&cf.atlas.eq(panel)&cf.predictor.eq(predictor)])
            counts[column]=row["discoveries"]
            slots[column]=row["slots"]
        display_counts.append({"endpoint":label,"trait":code,**counts})
        btn=x.loc[x.trait.eq(code)]
        top.update({"counts":counts,"slots":slots,
                    "fine":int(btn.loc[btn.spec_variant.eq("fine") & btn.analysis.eq("primary"),"fdr"].lt(ALPHA).sum()),
                    "spearman":int(btn.loc[btn.analysis.eq("spearman"),"fdr"].lt(ALPHA).sum())})
        basic[code]=top
        if code in ANCHOR:
            m=admissions.loc[code]
            cohorts.append({"trait":code,"endpoint":label,"accession":m.accession,
                            "cases":int(m.n_cases),"controls":int(m.n_controls),
                            "proxy":int(m.n_proxy) if pd.notna(m.n_proxy) else None,"nominal":None})
        else:
            entry=adm["endpoints"][code]
            cohorts.append({"trait":code,"endpoint":label,"accession":entry["accession"],
                            "cases":None,"controls":None,"proxy":None,"nominal":entry["nominal_n"]})
    ad=local.loc[local.trait.eq("AD_bellenguez2022")]
    ad_both=ad.primary_q.lt(ALPHA)&ad.gp_q.lt(ALPHA)
    primary_ad=set(ad.loc[ad.primary_q.lt(ALPHA),"cell_type"])
    ad_no_apoe=x.loc[x.trait.eq("AD_bellenguez2022")&x.analysis.eq("no_APOE")]
    lodo=read(Q/"lodo_stability.tsv")
    hd_source=x.loc[x.trait.eq("hd")&x.cell_type.eq("type i pneumocyte")]
    hd_masks=rows(hd_source.loc[hd_source.spec_variant.eq("primary")&
                                 hd_source.analysis.isin(["primary","no_HTT_region","no_MHC","covariate_adj","spearman"]),
                                 ["analysis","beta","se","p","fdr","r2","n_genes"]])
    adcp=read("results/central-peripheral-audit/ad_intersections.tsv")
    pdcp=read("results/central-peripheral-audit/pd_properties.tsv")
    pd_panel=pdcp.loc[pdcp.atlas.eq("ts2_body_ocular")&pdcp.primary_fdr_positive]
    adlabels={"hpa_brain":["microglia","macrophages & monocytes"],"ts2_body_ocular":["intermediate monocyte","macrophage"]}
    selected_cp=cp.loc[cp.endpoint.eq("AD_bellenguez2022") & cp.apply(lambda r:r.cell_type in adlabels[r.atlas],axis=1)]
    primary_hd=one(local.loc[local.trait.eq("hd")&local.cell_type.eq("type i pneumocyte")])
    md=one(ad.loc[ad.cell_type.eq("intermediate monocyte")])
    pd_top=one(pd_panel.nsmallest(1,"primary_p"))
    appendix_masks={
        "hd":hd_masks,
        "selected_ad":rows(selected_cp[["atlas","cell_type","predictor","beta","se","beta_std","q"]]),
        "pd_ts2_primary_hits":rows(pd_panel[["cell_type","primary_beta_std","rank_beta_std","primary_q","rank_q"]]),
    }
    facts={
        "basics":basic,"cohorts":cohorts,"counts_table":display_counts,"n_anchor_rows":len(first),
        "n_extension_rows":len(ext),"n_aggregate_rows":len(cp),"n_aggregate_families":len(cf),
        "n_evidence_atlas":len(atlas),"n_ts2_historical":len(local),"n_hpa_only":int(atlas.atlas.eq("hpa_brain").sum()),
        "ts2":intake["ts2_primary"],"hpa_labels":intake["hpa_labels"],"common_genes":len(hg_axes),
        "common_hpa_zero":int(hg_axes.hpa_all_48_zero.sum()),"g1_labels":len(qcs["spearman"]),
        "g1_delta":qcs["max_abs_delta"],"g2":rows(g2.loc[row_mask]),
        "ad":{"primary_and_gp":int(ad_both.sum()),"primary_and_donor":int((ad.primary_q.lt(ALPHA)&ad.donor_q.lt(ALPHA)).sum()),
              "primary_apoe_retained":len(primary_ad & set(ad_no_apoe.loc[ad_no_apoe.fdr.lt(ALPHA),"cell_type"])),
              "perfect_scheduled_lodo":int(lodo.significant_omissions.eq(lodo.total_omissions).sum()),
              "scheduled_lodo_slots":int(lodo.total_omissions.max()),
              "primary_intermediate_monocyte":md,
              "ad_hpa_both":int((adcp.atlas.eq("hpa_brain")&adcp.discovery_intersection.eq("both")).sum()),
              "ad_ts2_both":int((adcp.atlas.eq("ts2_body_ocular")&adcp.discovery_intersection.eq("both")).sum())},
        "ld":{"flagged":int(drivers.flagged.sum()),
              "primary_ad_driver":one(drivers.loc[drivers.trait.eq("AD_bellenguez2022")&
                                                 drivers.cell_type.eq("intermediate monocyte")&drivers.top_ranked]),
              "hd_ht_tss":one(drivers.loc[drivers.trait.eq("hd")&drivers.cell_type.eq("type i pneumocyte")&
                                           drivers.chr.eq(4)&drivers.prespecified_block])},
        "conditional":{"slots":len(cnd),"q_lt":int(cnd.q.lt(ALPHA).sum()),"max_vif":float(cnd.max_raw_vif.max()),
                       "positive":rows(cnd.loc[cnd.q.lt(ALPHA),["target","comparator","beta","se","q","reciprocal_q"]])},
        "hd":{"row":primary_hd,"lodo":one(read(EXT/"lodo_stability.tsv")),
              "leading_block_gene":one(driver_genes.loc[driver_genes.trait.eq("hd") &
                                                        driver_genes.cell_type.eq("type i pneumocyte") &
                                                        driver_genes.block_absolute_rank.eq(1)].nlargest(1,"published_primary_dfbetas")[
                                                            ["symbol","published_primary_dfbetas"]]),
              "non_noop":int(hd_source.loc[hd_source.spec_variant.str.startswith("lodo")&
                                           ~hd_source.spec_variant.eq("lodo_TSP13"),"fdr"].lt(ALPHA).sum())},
        "pd":{"primary_aggregate_ts2_lead":pd_top,"ts2_discoveries_retaining_positive":int(pd_panel.rank_beta.gt(0).sum())},
        "molecular":{"candidate_counts":registry["counts"],"held":int(decisions.decision.eq("held").sum()),
                     "unavailable":int(decisions.decision.eq("unavailable").sum()),"prod":mol["production_fits"],
                     "matched_adam10":mol["matched_snps"],"adam10_lead":mol["published_AD_sentinel"]["rsid"],
                     "n_outlier":mol["unconditioned_axis_n_outlier_variants"][0],
                     "ad_nominal_median":mol["ad_n_median"],"alasoo_n":mol["alasoo_n_max"],
                     "alasoo_eur":int(read(MG/"ancestry.tsv").query("source == 'alasoo'").EUR.iloc[0]),
                     "assay_counts":pre["checks"]["assays"]["primary_assays"]},
        "held_phenotypes":adm["held_phenotypes_without_named_eligible_release"],
        "plot_data":appendix_masks,
    }
    facts["control_provenance"]=rows(sch[["control","study","snp_accession_status"]] if "snp_accession_status" in sch else sch[["control","study"]])
    (OUT/"facts.json").write_text(json.dumps(facts,indent=2,sort_keys=True,allow_nan=False)+"\n")
    pd.DataFrame(display_counts).to_csv(OUT/"endpoint_discoveries.tsv",sep="\t",index=False)
    pd.DataFrame(cohorts).to_csv(OUT/"phenotype_sources.tsv",sep="\t",index=False,na_rep="NA")
    families=[]
    for (trait,variant,analysis),frame in x.groupby(["trait","spec_variant","analysis"],sort=False):
        families.append({"trait":trait,"atlas":"ts2_body_ocular","family":f"{trait}.{variant}.{analysis}",
                         "model":"seismic","tests":len(frame),"reported_fdr":int(frame.fdr.notna().sum()),
                         "q_below_0_05":int(frame.fdr.lt(ALPHA).sum()) if frame.fdr.notna().any() else None,
                         "diagnostic":analysis=="circshift_diag"})
    families.extend({"trait":r.endpoint,"atlas":r.atlas,"family":r.family,"model":"aggregate_expression_MAGMA",
                     "tests":r.slots,"reported_fdr":r.tested,"q_below_0_05":r.discoveries,"diagnostic":False}
                    for r in cf.itertuples())
    for trait in TRAITS:
        group=local.loc[local.trait.eq(trait)]
        for label,col in [("mean_conditioned_MAGMA","gp_q"),("donor_balanced_seismic","donor_q")]:
            d=group[col]
            families.append({"trait":trait,"atlas":"ts2_body_ocular","family":f"{trait}.{label}",
                             "model":label,"tests":len(d),"reported_fdr":int(d.notna().sum()),
                             "q_below_0_05":int(d.lt(ALPHA).sum()),"diagnostic":False})
    families.extend([{"trait":"all_planned","atlas":"ts2_body_ocular","family":"conditional_MAGMA_global",
                      "model":"conditional_MAGMA","tests":len(cnd),"reported_fdr":len(cnd),
                      "q_below_0_05":int(cnd.q.lt(ALPHA).sum()),"diagnostic":False},
                     {"trait":"extension_only","atlas":"ts2_body_ocular","family":"extension_pooled_primary",
                      "model":"seismic","tests":len(ext_primary),
                      "reported_fdr":int(ext_primary.fdr_across_admitted_primary.notna().sum()),
                      "q_below_0_05":int(ext_primary.fdr_across_admitted_primary.lt(ALPHA).sum()),"diagnostic":False}])
    pd.DataFrame(families).to_csv(OUT/"family_census.tsv",sep="\t",index=False,na_rep="NA")


if __name__ == "__main__":
    main()
