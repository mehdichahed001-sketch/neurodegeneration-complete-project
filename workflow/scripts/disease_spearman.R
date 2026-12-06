# Run the package's one-sided rank test on the same primary universe.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
stopifnot(identical(readLines(snakemake@input[["gate"]]), "G1 and G2 passed"))
s <- fread(snakemake@input[["specificity"]], colClasses = c(entrez = "character"))
z <- fread(snakemake@input[["magma"]], colClasses = c(GENE = "character"))
a <- fread(snakemake@input[["track_a"]])
mat <- as.matrix(s[, -"entrez"])
rownames(mat) <- s$entrez
ix <- match(s$entrez, z$GENE)
stopifnot(!anyNA(ix), !anyDuplicated(ix))
ranked <- seismicGWAS::get_ct_trait_associations(mat, z[ix], model = "spearman")
stopifnot(setequal(ranked$cell_type, a$cell_type))
a <- a[match(ranked$cell_type, cell_type)]
prov <- jsonlite::read_json(snakemake@input[["provenance"]])
a[, `:=`(analysis = "spearman", label = "sensitivity", p = ranked$pvalue, fdr = ranked$FDR,
          beta = NA_real_, se = NA_real_, t = NA_real_, r2 = NA_real_, n_influential = NA_integer_,
          top_influential = NA_character_, config_sha256 = prov$config_sha256, git_commit = prov$git_commit,
          inputs_digest = prov$inputs_digest, utc = prov$utc)]
fwrite(a, snakemake@output[[1]], sep = "\t", na = "NA")
jsonlite::write_json(list(genes = nrow(mat), groups = ncol(mat)),
                     snakemake@log[[1]], auto_unbox = TRUE, pretty = TRUE)
