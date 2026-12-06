directory <- commandArgs(trailingOnly = TRUE)[[1]]
x <- methods::as(Matrix::readMM(file.path(directory, "gene.mtx")), "CsparseMatrix")
rownames(x) <- readLines(file.path(directory, "genes.txt"), warn = FALSE)
label <- readLines(file.path(directory, "labels.txt"), warn = FALSE)
sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = x),
                                                   colData = S4Vectors::DataFrame(idents = label))
score <- seismicGWAS::calc_specificity(sce, min_avg_exp_ct = .01)
write.table(as.matrix(score), file.path(directory, "reference.tsv"), sep = "\t",
            quote = FALSE, col.names = NA, na = "NaN")
