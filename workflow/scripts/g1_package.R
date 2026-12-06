Sys.setlocale("LC_COLLATE", "C")
counts <- methods::as(Matrix::readMM(gzfile(snakemake@input[["counts"]])), "CsparseMatrix")
logs <- methods::as(Matrix::readMM(gzfile(snakemake@input[["logcounts"]])), "CsparseMatrix")
genes <- readLines(snakemake@input[["genes"]])
cells <- read.delim(snakemake@input[["cells"]], colClasses = "character", check.names = FALSE)
rownames(counts) <- rownames(logs) <- genes
colnames(counts) <- colnames(logs) <- sprintf("cell-%d", seq_len(nrow(cells)))
stopifnot(identical(dim(counts), dim(logs)))
sce <- SingleCellExperiment::SingleCellExperiment(
  assays = list(counts = counts, logcounts = logs),
  colData = S4Vectors::DataFrame(cell_type = cells$cell_type)
)
qc <- snakemake@config[["atlas"]][["qc"]]
score <- function(sce) {
  seismicGWAS::calc_specificity(
    sce, ct_label_col = "cell_type", min_ct_size = qc[["min_cells_per_group"]],
    min_cells_gene_exp = qc[["gene_min_cells"]], min_avg_exp_ct = qc[["gene_min_mean_log"]]
  )
}
package_scores <- score(sce)
write.table(as.matrix(package_scores), snakemake@output[["package_scores"]], sep = "\t",
            quote = FALSE, col.names = NA, na = "NaN")
set.seed(snakemake@config[["project"]][["seed"]])
# Reuse package group eligibility for the normalization sensitivity.
sce <- sce[, cells$cell_type %in% colnames(package_scores)]
clusters <- scran::quickCluster(sce)
sce <- scran::computeSumFactors(sce, clusters = clusters)
sce <- scuttle::logNormCounts(sce)
scran_scores <- score(sce)
write.table(as.matrix(scran_scores), snakemake@output[["scran_scores"]], sep = "\t",
            quote = FALSE, col.names = NA, na = "NaN")
jsonlite::write_json(
  list(cells = list(input = nrow(cells), output = ncol(sce)),
       genes = list(input = length(genes), package = nrow(package_scores), scran = nrow(scran_scores)),
       groups = list(package = ncol(package_scores), scran = ncol(scran_scores)),
       package_version = as.character(utils::packageVersion("seismicGWAS"))),
  snakemake@log[[1]], auto_unbox = TRUE, pretty = TRUE
)
