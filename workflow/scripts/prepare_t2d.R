source_data <- seismicGWAS::t2d_magma
required <- c("GENE", "ZSTAT", "NSNPS")
stopifnot(all(required %in% names(source_data)))
table <- setNames(source_data[required], c("entrez", "z", "nsnps"))
valid <- with(table, is.finite(entrez) & entrez > 0 & entrez == floor(entrez) &
                is.finite(z) & is.finite(nsnps) & nsnps > 0 & nsnps == floor(nsnps))
duplicates <- duplicated(table$entrez) | duplicated(table$entrez, fromLast = TRUE)
jsonlite::write_json(
  list(genes = list(input = nrow(table), output = sum(valid & !duplicates),
                    invalid = sum(!valid), duplicate_entrez = sum(duplicates)),
       package_version = as.character(utils::packageVersion("seismicGWAS"))),
  snakemake@log[[1]], auto_unbox = TRUE, pretty = TRUE
)
stopifnot(nrow(table) > 0, all(valid), !any(duplicates))
write.table(table, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
