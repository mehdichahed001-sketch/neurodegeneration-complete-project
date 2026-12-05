#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript workflow/scripts/package_example.R OUTPUT_TSV QC_JSON")
}
output_path <- args[[1L]]
qc_path <- args[[2L]]

sce <- seismicGWAS::tmfacs_sce_small
magma <- seismicGWAS::t2d_magma
expression <- SummarizedExperiment::assay(sce, "logcounts")
labels <- SummarizedExperiment::colData(sce)$cluster_name
group_counts <- table(labels)
retained_groups <- names(group_counts[group_counts >= 20])
cells_retained <- labels %in% retained_groups
genes_after_detection <- sum(
  Matrix::rowSums(expression[, cells_retained, drop = FALSE] != 0) >= 10
)

specificity <- seismicGWAS::calc_specificity(sce, ct_label_col = "cluster_name")
human_specificity <- seismicGWAS::translate_gene_ids(specificity, from = "mmu_symbol")
associations <- seismicGWAS::get_ct_trait_associations(human_specificity, magma)
example_type <- "Pancreas.beta cell"
influence <- seismicGWAS::find_inf_genes(example_type, human_specificity, magma)
influence[, cell_type := example_type]

result <- data.table::rbindlist(
  list(association = associations, influence = influence),
  use.names = TRUE,
  fill = TRUE,
  idcol = "result"
)
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(qc_path), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(result, output_path, sep = "\t", na = "NA")
jsonlite::write_json(
  list(
    package_version = as.character(utils::packageVersion("seismicGWAS")),
    cells = list(input = ncol(sce), retained_groups = sum(cells_retained)),
    groups = list(input = length(group_counts), specificity = ncol(specificity),
                  tested = nrow(associations)),
    genes = list(
      atlas_input = nrow(sce),
      after_detection = genes_after_detection,
      after_group_mean_filter = nrow(specificity),
      mouse_with_mapping = sum(rownames(specificity) %in% getFromNamespace(
        "mmu_hsa_mapping", "seismicGWAS"
      )$mmu_symbol),
      translated_human = nrow(human_specificity),
      magma_input = nrow(magma),
      tested = nrow(influence),
      influential = sum(influence$is_influential)
    ),
    snps = list(input = 0L, output = 0L)
  ),
  qc_path, auto_unbox = TRUE, pretty = TRUE
)
