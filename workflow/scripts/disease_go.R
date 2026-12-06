# Reuse the pinned clusterProfiler annotation and its DOSE enrichment routine.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
variants <- snakemake@params[["specificity_variants"]]
universes <- setNames(lapply(snakemake@input[["specificity"]], function(path) {
  fread(path, select = "entrez", colClasses = c(entrez = "character"))$entrez
}), variants)
jobs <- list()
for (index in seq_along(snakemake@input[["influence"]])) {
  trait <- snakemake@params[["traits"]][[index]]
  variant <- snakemake@params[["variants"]][[index]]
  genes <- fread(snakemake@input[["influence"]][[index]], colClasses = c(gene = "character"),
                 select = c("cell_type", "gene", "is_influential", "descriptive_fallback"))
  for (s in split(genes[is_influential == TRUE], by = "cell_type")) {
    jobs[[length(jobs) + 1L]] <- list(trait = trait, variant = variant, selected = s)
  }
}
threshold <- snakemake@config[["stats"]][["fdr"]]
annotation <- clusterProfiler:::get_GO_data(org.Hs.eg.db::org.Hs.eg.db, "BP", "ENTREZID")
results <- parallel::mclapply(jobs, function(job) {
  selected <- job$selected
  enriched <- suppressMessages(DOSE:::enricher_internal(
    selected$gene, pvalueCutoff = threshold, pAdjustMethod = "BH", universe = universes[[job$variant]],
    qvalueCutoff = 0.2, minGSSize = 10, maxGSSize = 500, USER_DATA = annotation
  ))
  terms <- as.data.table(as.data.frame(enriched))
  if (!nrow(terms)) return(NULL)
  head(terms[order(p.adjust), .(
    trait = job$trait, spec_variant = job$variant, cell_type = selected$cell_type[1],
    ontology = "BP", term_id = ID, description = Description, p = pvalue, fdr = p.adjust, count = Count,
    reason = if (selected$descriptive_fallback[1]) "descriptive_top_three" else "significant_association"
  )], 5L)
}, mc.cores = snakemake@threads, mc.set.seed = FALSE)
stopifnot(!any(vapply(results, inherits, logical(1), "try-error")))
schema <- data.table(trait = character(), spec_variant = character(), cell_type = character(),
                     ontology = character(), term_id = character(), description = character(),
                     p = numeric(), fdr = numeric(), count = integer(), reason = character())
terms <- rbindlist(c(list(schema), results), use.names = TRUE)
fwrite(terms, snakemake@output[[1]], sep = "\t")
jsonlite::write_json(list(groups = list(input = length(jobs), with_terms = uniqueN(terms[, .(trait, spec_variant, cell_type)])),
                          terms = nrow(terms), genes = as.list(vapply(universes, length, integer(1)))),
                     snakemake@log[[1]], auto_unbox = TRUE, pretty = TRUE)
