from pathlib import Path
import csv
import os

configfile: "config/analysis.yaml"
os.environ["PYTHONPATH"] = os.pathsep.join(filter(None, [str(Path("src").resolve()), os.environ.get("PYTHONPATH")]))

with open("config/inputs.tsv") as manifest:
    manifest_rows = list(csv.DictReader(manifest, delimiter="\t"))
input_directories = {"atlas": "data/raw/atlas", "gwas": "data/raw/gwas", "mapping": "ref",
                     "reference": "ref", "zenodo": "data/raw/zenodo"}
all_inputs = [f"{input_directories[row['kind']]}/{row['filename']}" for row in manifest_rows]
tissues = {name.split("_TSP1_", 1)[0]: f"data/raw/atlas/{name}" for name in config["atlas"]["files"]}
variants_m3 = ["primary", "paper_defaults", "fine"]
wildcard_constraints:
    tissue="|".join(tissues),
    variant="|".join(variants_m3)


rule all:
    input:
        "results/qc/g1_passed.json",
        expand("data/spec/{variant}.parquet", variant=variants_m3),


rule verify_inputs:
    input:
        files=all_inputs,
        manifest="config/inputs.tsv",
        configuration="config/analysis.yaml",
        verifier="workflow/scripts/inspect_inputs.py",
        review="docs/M2_REVIEW.md",
    output:
        stamp=touch("data/raw/metadata/m2_verified.flag"),
        genes="data/raw/metadata/gene_annotations.parquet",
    conda:
        "envs/py-atlas.yaml"
    log:
        "logs/verify_inputs.qc.json",
        "logs/inspect_inputs.qc.json",
    shell:
        "python {input.verifier:q} --manifest {input.manifest:q}"


rule cell_qc:
    input:
        atlas=lambda wc: tissues[wc.tissue],
        verified=rules.verify_inputs.output.stamp,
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
        genes=rules.verify_inputs.output.genes,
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
        genes=rules.verify_inputs.output.genes,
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
        stats=expand("data/stats/{tissue}.npz", tissue=tissues),
        cells=expand("data/stats/g1/{tissue}.cells.parquet", tissue=tissues),
        counts=expand("data/stats/g1/{tissue}.counts.npz", tissue=tissues),
        target=rules.global_target.output.target,
        genes=rules.verify_inputs.output.genes,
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
        "workflow/scripts/atlas.py"
