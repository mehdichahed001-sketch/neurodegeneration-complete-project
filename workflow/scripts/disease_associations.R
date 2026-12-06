# Production Track A from the frozen gene universe and approved G1/G2.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
stopifnot(identical(readLines(snakemake@input[["gate"]]), "G1 and G2 passed"))
s <- fread(snakemake@input[["specificity"]], colClasses = c(entrez = "character"), check.names = FALSE)
z <- fread(snakemake@input[["magma"]], colClasses = c(GENE = "character"))
ix <- match(s$entrez, z$GENE)
stopifnot(!anyNA(ix), !anyDuplicated(s$entrez), !anyDuplicated(z$GENE))
z <- z[ix]
mat <- as.matrix(s[, -"entrez"])
rownames(mat) <- s$entrez
stopifnot(all(is.finite(mat)), all(is.finite(z$ZSTAT)))
variant <- snakemake@wildcards[["variant"]]
trait <- snakemake@wildcards[["trait"]]
threshold <- snakemake@config[["stats"]][["fdr"]]

package_result <- seismicGWAS::get_ct_trait_associations(mat, z)
stopifnot(setequal(package_result$cell_type, colnames(mat)), all(is.finite(package_result$pvalue)))
fits <- rbindlist(lapply(colnames(mat), function(label) {
  fit <- summary(stats::lm(z$ZSTAT ~ mat[, label]))
  coefficient <- fit$coefficients[2, ]
  data.table(cell_type = label, beta = coefficient[1], se = coefficient[2],
             t = coefficient[3], r2 = fit$r.squared,
             lm_p = stats::pt(coefficient[3], df = nrow(mat) - 2L, lower.tail = FALSE))
}))
result <- merge(package_result, fits, by = "cell_type")
stopifnot(max(abs(result$pvalue - result$lm_p)) < 1e-10)
result[, lm_p := NULL]
setnames(result, c("pvalue", "FDR"), c("p", "fdr"))
groups <- fread(snakemake@input[["groups"]], check.names = FALSE)
stopifnot(!anyDuplicated(groups$group), setequal(groups$group, colnames(mat)))
meta <- groups[match(result$cell_type, group)]
result[, `:=`(trait = trait, trait_role = "disease",
               accession = snakemake@config[["traits"]][[trait]][["accession"]],
               atlas_release = snakemake@config[["atlas"]][["release"]], spec_variant = variant,
               analysis = "primary", label = if (variant == "primary") "primary" else "sensitivity",
               granularity = if (variant == "fine") "tissue_cell_type" else "cell_type",
               tissue = if (variant == "fine") meta$tissue else NA_character_,
               n_cells = meta$n_cells, n_donors = meta$n_donors,
               n_genes = nrow(mat), n_influential = NA_integer_, top_influential = NA_character_)]
setorder(result, p, cell_type)
targets <- result[fdr < threshold, cell_type]
fallback <- !length(targets) && variant == "primary"
if (fallback) targets <- head(result$cell_type, 3L)
go_template <- data.table(cell_type = character(), ontology = character(), term_id = character(),
                          description = character(), p = numeric(), fdr = numeric(), count = integer(),
                          reason = character())
go <- list(go_template)
influence <- list(data.table(cell_type = character(), gene = character(), specificity = numeric(),
                             zstat = numeric(), dfbetas = numeric(), is_influential = logical(),
                             descriptive_fallback = logical()))
message("Fitted ", nrow(result), " groups with ", length(targets), " influence analyses")
for (label in targets) {
  inf <- seismicGWAS::find_inf_genes(label, mat[, label, drop = FALSE], z)
  stopifnot(setequal(inf$gene, s$entrez), all(is.finite(inf$dfbetas)))
  inf[, `:=`(cell_type = label, descriptive_fallback = fallback)]
  influence[[length(influence) + 1L]] <- inf
  flagged <- inf[is_influential == TRUE, gene]
  result[cell_type == label, `:=`(n_influential = length(flagged),
                                  top_influential = paste(head(flagged, 5L), collapse = "|"))]
  if (length(flagged)) {
    enriched <- suppressMessages(clusterProfiler::enrichGO(
      gene = flagged, universe = rownames(mat), OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
      pvalueCutoff = threshold, qvalueCutoff = 0.2
    ))
    terms <- as.data.table(as.data.frame(enriched))
    if (nrow(terms)) {
      go[[length(go) + 1L]] <- head(terms[order(p.adjust),
        .(cell_type = label, ontology = "BP", term_id = ID, description = Description,
          p = pvalue, fdr = p.adjust, count = Count,
          reason = if (fallback) "descriptive_top_three" else "significant_association")], 5L)
    }
  }
}
provenance <- jsonlite::read_json(snakemake@input[["provenance"]])
result[, `:=`(config_sha256 = provenance$config_sha256, git_commit = provenance$git_commit,
               inputs_digest = provenance$inputs_digest, utc = provenance$utc)]
setcolorder(result, c("trait", "trait_role", "accession", "atlas_release", "spec_variant", "analysis",
                     "label", "granularity", "cell_type", "tissue", "n_cells", "n_donors", "n_genes",
                     "beta", "se", "t", "p", "fdr", "r2", "n_influential", "top_influential",
                     "config_sha256", "git_commit", "inputs_digest", "utc"))
fwrite(result, snakemake@output[["associations"]], sep = "\t", na = "NA")
fwrite(rbindlist(influence, use.names = TRUE), snakemake@output[["influence"]], sep = "\t")
fwrite(rbindlist(go), snakemake@output[["go"]], sep = "\t")
jsonlite::write_json(list(genes = list(input = nrow(z), output = nrow(mat)),
                          groups = list(input = ncol(mat), output = nrow(result)),
                          significant = sum(result$fdr < threshold), influence_tests = length(targets),
                          descriptive_fallback = fallback),
                     snakemake@log[[1]], auto_unbox = TRUE, pretty = TRUE)
