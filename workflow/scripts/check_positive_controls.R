# Run Track A independently for each required G2 control.
stopifnot(isTRUE(jsonlite::read_json(snakemake@input[["g1"]])$passed))
spec <- data.table::fread(snakemake@input[["specificity"]],
                          colClasses = c(entrez = "character"), check.names = FALSE)
ids <- spec[["entrez"]]
stopifnot(length(ids) > 0L, !anyNA(ids), !anyDuplicated(ids))
score <- as.matrix(spec[, setdiff(names(spec), "entrez"), with = FALSE])
rownames(score) <- ids
stopifnot(is.numeric(score), ncol(score) >= 2L, !anyDuplicated(colnames(score)))
controls <- snakemake@config[["traits"]]
threshold <- snakemake@config[["stats"]][["fdr"]]
beta_label <- controls[["T2D_bundled"]][["expected_cell_type"]]
ldl_label <- controls[["LDL_zenodo"]][["expected_cell_type"]]
fallback <- !beta_label %in% colnames(score)

run_control <- function(trait, path, labels) {
  stats <- list(trait = trait, targets = labels, passed = FALSE)
  evidence <- NULL
  tryCatch({
    if (!length(labels) || !all(labels %in% colnames(score))) {
      stop("Required cell-type label is absent from the primary specificity table")
    }
    gwas_table <- data.table::fread(path, colClasses = c(entrez = "character"))
    stopifnot(!anyDuplicated(gwas_table$entrez), !anyNA(gwas_table$entrez), all(is.finite(gwas_table$z)))
    genes <- intersect(rownames(score), gwas_table$entrez)
    s <- score[genes, , drop = FALSE]
    stats$genes <- list(atlas = nrow(score), control = nrow(gwas_table), shared = length(genes))
    if (length(genes) < 0.9 * nrow(score)) {
      stop("Atlas gene loss exceeds 10% in the control overlap")
    }
    usable <- colSums(is.finite(s))
    stats$genes$finite_by_cell_type <- as.list(usable)
    if (any(usable < 0.9 * length(genes))) {
      stop("Atlas gene loss exceeds 10% after the control's specificity complete-case check")
    }
    evidence <- seismicGWAS::get_ct_trait_associations(
      s, gwas_table[gwas_table$entrez %in% genes, ], magma_gene_col = "entrez", magma_z_col = "z", model = "linear"
    )
    stopifnot(setequal(evidence$cell_type, colnames(score)),
              all(is.finite(evidence$pvalue)), all(is.finite(evidence$FDR)))
    evidence[, rank := rank(pvalue, ties.method = "min")]
    evidence[, trait := trait]
    evidence[, n_genes := unname(usable[cell_type])]
    targets <- evidence[evidence$cell_type %in% labels, ]
    stats$tests <- nrow(evidence)
    stats$target_results <- as.data.frame(targets)
    stats$passed <- any(targets$FDR < threshold)
  }, error = function(e) {
    stats$error <<- conditionMessage(e)
  })
  list(stats = stats, evidence = evidence)
}

glycemic <- if (fallback) {
  run_control("Lymphocyte_count_zenodo", snakemake@input[["lymphocyte"]],
              intersect(c("b cell", "t cell"), colnames(score)))
} else {
  run_control("T2D_bundled", snakemake@input[["t2d"]], beta_label)
}
ldl <- run_control("LDL_zenodo", snakemake@input[["ldl"]], ldl_label)
passed <- glycemic$stats$passed && ldl$stats$passed
out <- list(passed = passed, fdr_threshold = threshold, beta_group_eligible = !fallback,
            controls = list(glycemic$stats, ldl$stats),
            package_version = as.character(utils::packageVersion("seismicGWAS")))

evidence <- data.table::rbindlist(list(glycemic$evidence, ldl$evidence))
if (!nrow(evidence)) {
  evidence <- data.table::data.table(cell_type = character(), pvalue = numeric(),
                                     FDR = numeric(), rank = integer(), trait = character(),
                                     n_genes = integer())
}
data.table::fwrite(evidence, snakemake@output[["associations"]], sep = "\t")
jsonlite::write_json(out, snakemake@log[[1]], pretty = TRUE, auto_unbox = TRUE)
jsonlite::write_json(out, snakemake@output[["qc"]], pretty = TRUE, auto_unbox = TRUE)
format_control <- function(x) {
  text <- paste0("- ", x$trait, if (x$passed) " passed." else " failed.")
  if (!is.null(x$error)) return(paste(text, x$error))
  targets <- x$target_results
  paste(text, paste0(targets$cell_type, " (p ", format(targets$pvalue, digits = 4),
                     ", FDR ", format(targets$FDR, digits = 4),
                     ", rank ", targets$rank, " of ", x$tests, ")", collapse = "; "))
}
writeLines(c("# Gate report", "", "Production G1 passed before the G2 workflow ran.",
             if (passed) "G2 passed." else "G2 failed.",
             "", vapply(out$controls, format_control, character(1))), snakemake@output[["report"]])
