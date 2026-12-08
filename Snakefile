from pathlib import Path
import csv

configfile: "config/analysis.yaml"
source_dir = str(Path("src").resolve())
shell.prefix("set -euo pipefail; export PYTHONPATH={source_dir:q}${{PYTHONPATH:+:$PYTHONPATH}}; ")

with open("config/inputs.tsv") as manifest:
    manifest_rows = list(csv.DictReader(manifest, delimiter="\t"))
input_directories = {"atlas": "data/raw/atlas", "gwas": "data/raw/gwas", "mapping": "ref",
                     "reference": "ref", "zenodo": "data/raw/zenodo"}
atlas_inputs = [f"{input_directories[row['kind']]}/{row['filename']}" for row in manifest_rows
                if row["kind"] in ("atlas", "mapping")]
manifest_by_key = {row["key"]: row for row in manifest_rows}
disease_traits = [trait for trait, details in config["traits"].items() if details["source"] == "gwas"]
tissues = {name.split("_TSP1_", 1)[0]: f"data/raw/atlas/{name}" for name in config["atlas"]["files"]}
variants_m3 = ["primary", "paper_defaults", "fine"]
with open("results/qc/gene_attrition.tsv") as audit_table:
    robustness_variants = [row["variant"] for row in csv.DictReader(audit_table, delimiter="\t")
                           if row["variant"] not in variants_m3]
wildcard_constraints:
    tissue="|".join(tissues),
    variant="|".join(variants_m3),
    robust_variant="|".join(robustness_variants),
    trait="|".join(disease_traits)


def path_for(key):
    row = manifest_by_key[key]
    return f"{input_directories[row['kind']]}/{row['filename']}"


rule all:
    input:
        "results/qc/g1_passed.json",
        "results/core/associations.tsv",
        "results/core/associations.tsv.gz",
        "report/report.pdf",
        "results/figures/F1_rulegraph.png",
        "results/qc/lodo_stability.tsv",
        "results/qc/risk_genes.tsv",
        "results/influential/go.tsv",
        expand("results/gp/{trait}.tsv", trait=disease_traits),


rule verify_inputs:
    input:
        files=[path_for(key) for key in manifest_by_key],
        manifest="config/inputs.tsv",
        verifier="workflow/scripts/inspect_inputs.py",
    output:
        touch("data/raw/metadata/inputs_verified.flag"),
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_inputs.qc.json",
    shell:
        "python {input.verifier:q} --manifest {input.manifest:q} --checksums-only"


rule verify_atlas_inputs:
    input:
        files=atlas_inputs,
        manifest="config/inputs.tsv",
        configuration="config/analysis.yaml",
        verifier="workflow/scripts/inspect_inputs.py",
        reader="src/seismic_ts2/io.py",
        review="docs/M2_REVIEW.md",
    output:
        stamp=touch("data/raw/metadata/atlas_verified.flag"),
        genes="data/raw/metadata/gene_annotations.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_atlas_inputs.qc.json",
        "logs/inspect_atlas_inputs.qc.json",
    shell:
        "python {input.verifier:q} --manifest {input.manifest:q} --scope atlas"


rule verify_ld_inputs:
    input:
        archive=path_for("g1000_eur_archive"),
        locations=path_for("NCBI37.3_gene_loc"),
        manifest="config/inputs.tsv",
        verifier="workflow/scripts/inspect_inputs.py",
    output:
        expand("ref/g1000_eur.{ext}", ext=["bed", "bim", "fam", "synonyms"]),
        touch("data/raw/metadata/ld_verified.flag"),
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_ld_inputs.qc.json",
        "logs/inspect_ld_inputs.qc.json",
    shell:
        "python {input.verifier:q} --manifest {input.manifest:q} --scope ld"


rule harmonize:
    input:
        raw=lambda wc: path_for(config["traits"][wc.trait]["input_key"]),
        manifest="config/inputs.tsv",
        preparer="workflow/scripts/prepare_gwas.py",
        implementation="src/seismic_ts2/gwas.py",
    output:
        pval="data/gwas/{trait}.pval",
        qc="data/gwas/{trait}.preparation.json",
    params:
        key=lambda wc: config["traits"][wc.trait]["input_key"],
        cohort_size=lambda wc: config["traits"][wc.trait]["cohort_size_upper_bound"],
        p_floor=config["magma"]["p_floor"],
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/harmonize/{trait}.qc.json",
    resources:
        mem_mb=5000,
    shell:
        "python {input.preparer:q} {params.key:q} {input.manifest:q} {input.raw:q} "
        "{output.pval:q} {log:q} --p-floor {params.p_floor} --cohort-size {params.cohort_size} "
        "&& cp {log:q} {output.qc:q}"


rule verify_ld_overlap:
    input:
        pval=rules.harmonize.output.pval,
        qc=rules.harmonize.output.qc,
        reference=rules.verify_ld_inputs.output,
        implementation="src/seismic_ts2/gwas.py",
    output:
        touch("data/gwas/{trait}.ld_checked.flag"),
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_ld_overlap/{trait}.qc.json",
    resources:
        mem_mb=2500,
    script:
        "workflow/scripts/check_ld.py"


rule audit_pd_coverage:
    input:
        raw=path_for("PD_nalls2019"),
        manifest="config/inputs.tsv",
        prepared="data/gwas/PD_nalls2019.pval",
        preparation="data/gwas/PD_nalls2019.preparation.json",
        reference=rules.verify_ld_inputs.output,
        chain_38_to_37="ref/pd-coordinate-audit/hg38ToHg19.over.chain.gz",
        chain_37_to_38="ref/pd-coordinate-audit/hg19ToHg38.over.chain.gz",
        liftover="ref/pd-coordinate-audit/lift-env/bin/liftOver",
        implementation="src/seismic_ts2/pd_coverage.py",
    output:
        "data/gwas/PD_nalls2019.coverage.json",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/audit_pd_coverage.qc.json",
    resources:
        mem_mb=10000,
    script:
        "workflow/scripts/audit_pd_coverage.py"


rule audit_common_coverage:
    input:
        raw=lambda wc: path_for(config["traits"][wc.trait]["input_key"]),
        manifest="config/inputs.tsv",
        bim="ref/g1000_eur.bim",
        genes=path_for("NCBI37.3_gene_loc"),
        leads=lambda wc: ["data/raw/metadata/common_coverage/PGS000902.txt.gz"]
                         if wc.trait == "PD_nalls2019" else [],
        original_pd_audit=lambda wc: ["results/qc/PD_nalls2019.original_coverage.json"]
                                     if wc.trait == "PD_nalls2019" else [],
        implementation="src/seismic_ts2/common_coverage.py",
        release_fields="src/seismic_ts2/gwas.py",
        rsid_parser="src/seismic_ts2/pd_coverage.py",
    output:
        qc="data/gwas/common_coverage/{trait}.json",
        genes="data/gwas/common_coverage/{trait}.genes.tsv",
        loci="data/gwas/common_coverage/{trait}.loci.tsv",
        candidate="data/gwas/common_coverage/{trait}.candidate.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/common_coverage/{trait}.qc.json",
    resources:
        mem_mb=6500,
    script:
        "workflow/scripts/audit_common_coverage.py"


rule prepare_primary_magma_input:
    input:
        candidate=rules.audit_common_coverage.output.candidate,
        qc=rules.audit_common_coverage.output.qc,
        amendment="analysis_plan.md",
    output:
        pval="data/gwas/{trait}.primary.pval",
        qc="data/gwas/{trait}.primary_input.json",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/primary_magma_input/{trait}.qc.json",
    script:
        "workflow/scripts/prepare_primary_magma_input.py"


rule magma_annotate:
    input:
        bim="ref/g1000_eur.bim",
        genes=path_for("NCBI37.3_gene_loc"),
        binary="ref/bin/magma",
    output:
        annot="data/magma/g1000_35_10.genes.annot",
        magma_log="data/magma/g1000_35_10.log",
    conda:
        "envs/py-atlas.yaml"
    params:
        gene_md5=manifest_by_key["NCBI37.3_gene_loc"]["md5_expected"],
        window=config["magma"]["window"],
    log:
        "logs/magma_annotate.qc.json",
    script:
        "workflow/scripts/magma_annotate.py"


rule magma_gene:
    input:
        pval=rules.prepare_primary_magma_input.output.pval,
        preparation=rules.prepare_primary_magma_input.output.qc,
        annotation=rules.magma_annotate.output.annot,
        locations=path_for("NCBI37.3_gene_loc"),
        reference=rules.verify_ld_inputs.output,
        binary="ref/bin/magma",
        seed_code="src/seismic_ts2/stats_cube.py",
    output:
        genes="data/magma/{trait}.genes.out",
        raw="data/magma/{trait}.genes.raw",
        magma_log="data/magma/{trait}.log",
    conda:
        "envs/py-atlas.yaml"
    params:
        project_seed=config["project"]["seed"],
    log:
        "logs/magma_gene/{trait}.qc.json",
    resources:
        mem_mb=8000,
    script:
        "workflow/scripts/magma_gene.py"


rule prepare_t2d:
    output:
        "data/magma/T2D_bundled.z.tsv",
    log:
        "logs/prepare_t2d.qc.json",
    script:
        "workflow/scripts/prepare_t2d.R"


rule cell_qc:
    input:
        atlas=lambda wc: tissues[wc.tissue],
        verified=rules.verify_atlas_inputs.output.stamp,
        code=["src/seismic_ts2/io.py", "src/seismic_ts2/stats_cube.py"],
    output:
        cells="data/stats/qc/{tissue}.cells.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/cell_qc/{tissue}.qc.json",
    benchmark:
        "benchmarks/cell_qc/{tissue}.tsv"
    resources:
        mem_mb=4500,
    script:
        "workflow/scripts/atlas.py"


rule global_target:
    input:
        cells=expand("data/stats/qc/{tissue}.cells.parquet", tissue=tissues),
    output:
        target="data/stats/qc/global_target.json",
        sample="data/stats/qc/g1_sample.parquet",
    params:
        tissues=list(tissues),
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/global_target.qc.json",
    script:
        "workflow/scripts/atlas.py"


rule tissue_stats:
    input:
        atlas=lambda wc: tissues[wc.tissue],
        cells=rules.cell_qc.output.cells,
        target=rules.global_target.output.target,
        sample=rules.global_target.output.sample,
        genes=rules.verify_atlas_inputs.output.genes,
        code=["src/seismic_ts2/io.py", "src/seismic_ts2/stats_cube.py"],
    output:
        stats="data/stats/{tissue}.npz",
        sample_counts="data/stats/g1/{tissue}.counts.npz",
        sample_cells="data/stats/g1/{tissue}.cells.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/tissue_stats/{tissue}.qc.json",
    benchmark:
        "benchmarks/tissue_stats/{tissue}.tsv"
    resources:
        mem_mb=6000,
    script:
        "workflow/scripts/atlas.py"


rule merge_cube:
    input:
        stats=expand("data/stats/{tissue}.npz", tissue=tissues),
        genes=rules.verify_atlas_inputs.output.genes,
    output:
        cube=directory("data/stats/cube.zarr"),
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/merge_cube.qc.json",
    script:
        "workflow/scripts/atlas.py"


rule g1_prepare:
    input:
        implementation="src/seismic_ts2/specificity.py",
        stats_code="src/seismic_ts2/stats_cube.py",
        stats=expand("data/stats/{tissue}.npz", tissue=tissues),
        cells=expand("data/stats/g1/{tissue}.cells.parquet", tissue=tissues),
        counts=expand("data/stats/g1/{tissue}.counts.npz", tissue=tissues),
        target=rules.global_target.output.target,
        genes=rules.verify_atlas_inputs.output.genes,
    output:
        cells="data/stats/g1/cells.tsv",
        genes="data/stats/g1/genes.txt",
        counts="data/stats/g1/counts.mtx.gz",
        logcounts="data/stats/g1/logcounts.mtx.gz",
        scores="data/stats/g1/streaming.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/g1_prepare.qc.json",
    benchmark:
        "benchmarks/g1_prepare.tsv"
    resources:
        mem_mb=8000,
    script:
        "workflow/scripts/g1_prepare.py"


rule g1_package:
    input:
        cells=rules.g1_prepare.output.cells,
        genes=rules.g1_prepare.output.genes,
        counts=rules.g1_prepare.output.counts,
        logcounts=rules.g1_prepare.output.logcounts,
    output:
        package_scores="data/stats/g1/package.tsv",
        scran_scores="data/stats/g1/scran.tsv",
    log:
        "logs/g1_package.qc.json",
    resources:
        mem_mb=16000,
    # The R environment includes the pinned GitHub package installed per README.
    script:
        "workflow/scripts/g1_package.R"


rule g1_compare:
    input:
        streaming=rules.g1_prepare.output.scores,
        package_scores=rules.g1_package.output.package_scores,
        scran_scores=rules.g1_package.output.scran_scores,
        implementation="src/seismic_ts2/gates.py",
    output:
        "results/qc/g1_passed.json",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/g1_compare.qc.json",
    script:
        "workflow/scripts/g1_compare.py"


rule specificity:
    input:
        loss_gate="results/qc/gene_loss_passed.json",
        audit="results/qc/gene_attrition.tsv",
        implementation="src/seismic_ts2/specificity.py",
        cube=rules.merge_cube.output.cube,
        gate=rules.g1_compare.output[0],
    output:
        specificity="data/spec/{variant}.parquet",
        groups="data/spec/{variant}.groups.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/specificity/{variant}.qc.json",
    resources:
        mem_mb=6000,
    script:
        "workflow/scripts/robustness_specificity.py"


rule audit_gene_attrition:
    input:
        cube=rules.merge_cube.output.cube,
        annotations=rules.verify_atlas_inputs.output.genes,
        inspection=rules.verify_atlas_inputs.log[1],
        hgnc=path_for("HGNC_complete_set"),
        g1=rules.g1_compare.output[0],
        ocular_protocol="docs/OCULAR_MICROGLIA_PROTOCOL.md",
        specificity_code="src/seismic_ts2/specificity.py",
    output:
        summary="results/qc/gene_attrition.tsv",
        biotypes="results/qc/gene_attrition_by_biotype.tsv",
        mapped="data/stats/qc/gene_attrition_mapped.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/audit_gene_attrition.qc.json",
    resources:
        mem_mb=3500,
    script:
        "workflow/scripts/audit_gene_attrition.py"


rule audit_gene_score_overlap:
    input:
        attrition=rules.audit_gene_attrition.output.summary,
        mapped=rules.audit_gene_attrition.output.mapped,
        magma=expand("data/magma/{trait}.genes.out", trait=disease_traits),
        coverage=expand("data/gwas/common_coverage/{trait}.genes.tsv", trait=disease_traits),
    output:
        "results/qc/gene_attrition_score_overlap.tsv",
    params:
        traits=disease_traits,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/audit_gene_score_overlap.qc.json",
    script:
        "workflow/scripts/audit_gene_score_overlap.py"


rule verify_gene_loss:
    input:
        amendment="docs/GENE_LOSS_AMENDMENT.md",
        g1=rules.g1_compare.output[0],
        summary=rules.audit_gene_attrition.output.summary,
        biotypes=rules.audit_gene_attrition.output.biotypes,
        mapped=rules.audit_gene_attrition.output.mapped,
        overlap=rules.audit_gene_score_overlap.output[0],
        annotations=rules.verify_atlas_inputs.output.genes,
        cube=rules.merge_cube.output.cube,
        magma=expand("data/magma/{trait}.genes.out", trait=disease_traits),
        windows=expand("data/gwas/common_coverage/{trait}.genes.tsv", trait=disease_traits),
    output:
        gate="results/qc/gene_loss_passed.json",
        stages="results/qc/gene_loss_denominators.tsv",
        exclusions="results/qc/primary_score_exclusions.tsv",
    params:
        traits=disease_traits,
        limit=0.10,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_gene_loss.qc.json",
    script:
        "workflow/scripts/verify_gene_loss.py"


rule prepare_zenodo_controls:
    input:
        archive=path_for("seismic_all_data"),
    output:
        ldl="data/magma/LDL_zenodo.z.tsv",
        lymphocyte="data/magma/Lymphocyte_count_zenodo.z.tsv",
    params:
        md5=manifest_by_key["seismic_all_data"]["md5_expected"],
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/prepare_zenodo_controls.qc.json",
    script:
        "workflow/scripts/prepare_zenodo_controls.py"


rule build_gene_universe:
    input:
        annotations=rules.verify_atlas_inputs.output.genes,
        specificity="data/spec/primary.parquet",
        magma=expand("data/magma/{trait}.genes.out", trait=disease_traits),
        implementation="src/seismic_ts2/genes.py",
    output:
        universe="data/universe.tsv",
        specificity="data/spec/primary.entrez.tsv",
        overlap="results/qc/gene_overlap.tsv",
    params:
        traits=disease_traits,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/build_gene_universe.qc.json",
    script:
        "workflow/scripts/build_gene_universe.py"


rule check_positive_controls:
    input:
        g1=rules.g1_compare.output[0],
        universe=rules.build_gene_universe.output.universe,
        specificity=rules.build_gene_universe.output.specificity,
        t2d=rules.prepare_t2d.output[0],
        ldl=rules.prepare_zenodo_controls.output.ldl,
        lymphocyte=rules.prepare_zenodo_controls.output.lymphocyte,
    output:
        associations="results/qc/control_associations.tsv",
        qc="results/qc/g2_controls.json",
        report="results/qc/gates_report.md",
    log:
        "logs/check_positive_controls.qc.json",
    resources:
        mem_mb=6000,
    script:
        "workflow/scripts/check_positive_controls.R"


rule mark_gates_passed:
    input:
        g1=rules.g1_compare.output[0],
        g2=rules.check_positive_controls.output.qc,
    output:
        "results/qc/gates_passed.flag",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/mark_gates_passed.qc.json",
    script:
        "workflow/scripts/mark_gates_passed.py"


rule disease_specificity:
    input:
        gate=rules.mark_gates_passed.output[0],
        universe=rules.build_gene_universe.output.universe,
        specificity=rules.specificity.output.specificity,
    output:
        "data/spec/{variant}.disease.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/disease_specificity/{variant}.qc.json",
    script:
        "workflow/scripts/disease_specificity.py"


rule association_provenance:
    input:
        gate=rules.mark_gates_passed.output[0],
        config="config/analysis.yaml",
        manifest="config/inputs.tsv",
        association_code="workflow/scripts/disease_associations.R",
    output:
        "data/associations/provenance.json",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/association_provenance.qc.json",
    script:
        "workflow/scripts/association_provenance.py"


rule disease_associations:
    input:
        gate=rules.mark_gates_passed.output[0],
        specificity=rules.disease_specificity.output[0],
        groups=rules.specificity.output.groups,
        magma=rules.magma_gene.output.genes,
        provenance=rules.association_provenance.output[0],
    output:
        associations="data/associations/track_a/{trait}.{variant}.tsv",
        influence="data/associations/influence/{trait}.{variant}.tsv",
    log:
        "logs/disease_associations/{trait}.{variant}.qc.json",
    resources:
        mem_mb=3500,
    script:
        "workflow/scripts/disease_associations.R"


rule collect_primary_associations:
    input:
        expand("data/associations/track_a/{trait}.{variant}.tsv", trait=disease_traits, variant=variants_m3),
    output:
        "data/associations/track_a.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/collect_primary_associations.qc.json",
    script:
        "workflow/scripts/collect_associations.py"


rule disease_gene_tables:
    input:
        gate=rules.mark_gates_passed.output[0],
        universe=rules.build_gene_universe.output.universe,
        magma=expand("data/magma/{trait}.genes.out", trait=disease_traits),
        influence=expand("data/associations/influence/{trait}.{variant}.tsv", trait=disease_traits, variant=variants_m3),
    output:
        risk="results/qc/risk_genes.tsv",
        influence="results/influential/genes.tsv",
    params:
        traits=disease_traits,
        fits=[(trait, variant) for trait in disease_traits for variant in variants_m3],
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/disease_gene_tables.qc.json",
    script:
        "workflow/scripts/disease_gene_tables.py"



rule disease_go:
    input:
        gate=rules.mark_gates_passed.output[0],
        specificity=expand("data/spec/{variant}.disease.tsv", variant=variants_m3),
        influence=expand("data/associations/influence/{trait}.{variant}.tsv", trait=disease_traits, variant=variants_m3),
    output:
        "results/influential/go.tsv",
    params:
        traits=[trait for trait in disease_traits for variant in variants_m3],
        variants=variants_m3 * len(disease_traits),
        specificity_variants=variants_m3,
    threads: 6
    resources:
        mem_mb=14000,
    log:
        "logs/disease_go.qc.json",
    script:
        "workflow/scripts/disease_go.R"


rule verify_track_b:
    input:
        gate=rules.mark_gates_passed.output[0],
        specificity="data/spec/primary.disease.tsv",
        magma=expand("data/magma/{trait}.genes.out", trait=disease_traits),
        track_a=expand("data/associations/track_a/{trait}.primary.tsv", trait=disease_traits),
        influence=expand("data/associations/influence/{trait}.primary.tsv", trait=disease_traits),
        implementation="src/seismic_ts2/ols.py",
    output:
        "results/qc/track_b_equivalence.json",
    params:
        traits=disease_traits,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_track_b.qc.json",
    script:
        "workflow/scripts/verify_track_b.py"


rule robustness_provenance:
    input:
        gate=rules.mark_gates_passed.output[0],
        config="config/analysis.yaml",
        manifest="config/inputs.tsv",
        code=["workflow/scripts/disease_robustness.py", "workflow/scripts/disease_spearman.R",
              "src/seismic_ts2/ols.py"],
    output:
        "data/associations/robustness_provenance.json",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/robustness_provenance.qc.json",
    script:
        "workflow/scripts/association_provenance.py"


rule robustness_specificity:
    input:
        gate=rules.mark_gates_passed.output[0],
        approval=rules.verify_gene_loss.output.gate,
        equivalence=rules.verify_track_b.output[0],
        cube=rules.merge_cube.output.cube,
        universe=rules.build_gene_universe.output.universe,
        audit=rules.audit_gene_attrition.output.summary,
        implementation="src/seismic_ts2/specificity.py",
    output:
        specificity="data/spec/extra/{robust_variant}.parquet",
        groups="data/spec/extra/{robust_variant}.groups.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/robustness_specificity/{robust_variant}.qc.json",
    resources:
        mem_mb=3800,
    script:
        "workflow/scripts/robustness_specificity.py"


rule gene_covariates:
    input:
        gate=rules.mark_gates_passed.output[0],
        universe=rules.build_gene_universe.output.universe,
        cube=rules.merge_cube.output.cube,
        specificity="data/spec/primary.disease.tsv",
        groups="data/spec/primary.groups.tsv",
    output:
        mean="data/gp/mean_log_expr.tsv",
        labels="data/gp/cell_type_labels.tsv",
        covar="data/gp/primary.tsv",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/gene_covariates.qc.json",
    script:
        "workflow/scripts/gene_covariates.py"


rule disease_robustness:
    input:
        gate=rules.mark_gates_passed.output[0],
        equivalence=rules.verify_track_b.output[0],
        primary="data/spec/primary.disease.tsv",
        primary_groups="data/spec/primary.groups.tsv",
        magma=rules.magma_gene.output.genes,
        specificities=expand("data/spec/extra/{robust_variant}.parquet", robust_variant=robustness_variants),
        groups=expand("data/spec/extra/{robust_variant}.groups.tsv", robust_variant=robustness_variants),
        mean=rules.gene_covariates.output.mean,
        provenance=rules.robustness_provenance.output[0],
        track_a="data/associations/track_a/{trait}.primary.tsv",
        implementation="src/seismic_ts2/ols.py",
    output:
        "data/associations/track_b/{trait}.tsv",
    params:
        variants=robustness_variants,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/disease_robustness/{trait}.qc.json",
    resources:
        mem_mb=2200,
    script:
        "workflow/scripts/disease_robustness.py"


rule disease_spearman:
    input:
        gate=rules.mark_gates_passed.output[0],
        equivalence=rules.verify_track_b.output[0],
        specificity="data/spec/primary.disease.tsv",
        magma=rules.magma_gene.output.genes,
        track_a="data/associations/track_a/{trait}.primary.tsv",
        provenance=rules.robustness_provenance.output[0],
    output:
        "data/associations/spearman/{trait}.tsv",
    log:
        "logs/disease_spearman/{trait}.qc.json",
    resources:
        mem_mb=3500,
    script:
        "workflow/scripts/disease_spearman.R"


rule magma_gene_property:
    input:
        gate=rules.mark_gates_passed.output[0],
        genes_raw=rules.magma_gene.output.raw,
        binary="ref/bin/magma",
        covar=rules.gene_covariates.output.covar,
        labels=rules.gene_covariates.output.labels,
    output:
        raw="results/gp/{trait}.gsa.out",
        table="results/gp/{trait}.tsv",
        magma_log="results/gp/{trait}.log",
    conda:
        "envs/py-atlas.yaml",
    log:
        "logs/magma_gene_property/{trait}.qc.json",
    resources:
        mem_mb=4500,
    script:
        "workflow/scripts/magma_gene_property.py"


rule collect_all_associations:
    input:
        rules.collect_primary_associations.output[0],
        expand("data/associations/track_b/{trait}.tsv", trait=disease_traits),
        expand("data/associations/spearman/{trait}.tsv", trait=disease_traits),
    output:
        "results/core/associations.tsv",
        "results/core/associations.tsv.gz",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/collect_all_associations.qc.json",
    script:
        "workflow/scripts/collect_associations.py"


rule lodo_stability:
    input:
        rules.collect_all_associations.output[0],
    output:
        "results/qc/lodo_stability.tsv",
    params:
        variants=robustness_variants,
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/lodo_stability.qc.json",
    script:
        "workflow/scripts/lodo_stability.py"


rule workflow_graph:
    input:
        "Snakefile", "config/analysis.yaml",
    output:
        "results/figures/F1_rulegraph.png",
    log:
        "logs/workflow_graph.qc.json",
    script:
        "workflow/scripts/workflow_graph.py"


rule enrichment_figures:
    input:
        associations=rules.collect_all_associations.output[0],
        controls=rules.check_positive_controls.output.associations,
        cube=rules.merge_cube.output.cube,
        groups="data/spec/primary.groups.tsv",
        specificity=rules.build_gene_universe.output.specificity,
        genes=rules.disease_gene_tables.output.influence,
        gp="results/gp/AD_bellenguez2022.tsv",
        influences=expand("data/associations/influence/{trait}.primary.tsv", trait=disease_traits),
    output:
        atlas="results/figures/F2_atlas_qc.png",
        controls="results/figures/F3_positive_controls.png",
        heatmap="results/figures/F4_primary_heatmap.png",
        ranked="results/figures/F5_ranked_primary.png",
        forest="results/figures/F6_sensitivity.png",
        influence="results/figures/F7_influential_genes.png",
        specificity="results/figures/F8_gene_specificity.png",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/enrichment_figures.qc.json",
    script:
        "workflow/scripts/enrichment_figures.py"


rule report_tables:
    input:
        associations=rules.collect_all_associations.output[1],
        g1=rules.g1_compare.output[0],
        g2=rules.check_positive_controls.output.qc,
        control_tests=rules.check_positive_controls.output.associations,
        attrition=rules.audit_gene_attrition.output.summary,
        overlap=rules.build_gene_universe.output.overlap,
        exclusions=rules.verify_gene_loss.output.exclusions,
        lodo=rules.lodo_stability.output[0],
        risk=rules.disease_gene_tables.output.risk,
        influence=rules.disease_gene_tables.output.influence,
        gp=expand("results/gp/{trait}.tsv", trait=disease_traits),
    output:
        "report/_results.qmd",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/report_tables.qc.json",
    script:
        "workflow/scripts/report_tables.py"


rule render_report:
    input:
        source="report/report.qmd",
        tables=rules.report_tables.output[0],
        figures=rules.enrichment_figures.output,
    output:
        "report/report.pdf",
    log:
        "logs/render_report.qc.json",
    script:
        "workflow/scripts/render_report.py"
