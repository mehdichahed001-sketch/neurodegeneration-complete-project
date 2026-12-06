testthat::test_that("G2 reports FDR evidence and uses lymphocyte fallback only for beta ineligibility", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  caller_class <- methods::setClass(
    "G2FixtureCaller", slots = c(input = "list", output = "list", config = "list", log = "list")
  )
  run_fixture <- function(beta = TRUE, flip_t2d = FALSE) {
    directory <- tempfile()
    dir.create(directory)
    on.exit(unlink(directory, recursive = TRUE))
    gene <- as.character(seq_len(100))
    x <- seq(0.01, 0.99, length.out = length(gene))
    profile <- data.frame(entrez = gene, first = x, hepatocyte = 1 - x)
    names(profile)[2] <- if (beta) "type b pancreatic cell" else "t cell"
    paths <- lapply(c("g1", "specificity", "t2d", "ldl", "lymphocyte", "associations", "qc", "report", "log"),
                    function(name) file.path(directory, name))
    names(paths) <- c("g1", "specificity", "t2d", "ldl", "lymphocyte", "associations", "qc", "report", "log")
    jsonlite::write_json(list(passed = TRUE), paths$g1, auto_unbox = TRUE)
    data.table::fwrite(profile, paths$specificity, sep = "\t")
    for (name in c("t2d", "ldl", "lymphocyte")) {
      z <- if (name == "ldl" || (name == "t2d" && flip_t2d)) 1 - x else x
      data.table::fwrite(data.frame(entrez = gene, z = z + sin(seq_along(x)) / 100),
                         paths[[name]], sep = "\t")
    }
    caller <- caller_class(input = paths[c("g1", "specificity", "t2d", "ldl", "lymphocyte")],
                           output = paths[c("associations", "qc", "report")], log = paths["log"],
                           config = list(stats = list(fdr = 0.05),
                                         traits = list(T2D_bundled = list(expected_cell_type = "type b pancreatic cell"),
                                                       LDL_zenodo = list(expected_cell_type = "hepatocyte"))))
    sys.source(file.path(root, "workflow/scripts/check_positive_controls.R"),
               envir = list2env(list(snakemake = caller), parent = globalenv()))
    jsonlite::read_json(paths$qc)
  }
  primary <- run_fixture()
  testthat::expect_true(primary$passed)
  testthat::expect_identical(primary$controls[[1]]$trait, "T2D_bundled")
  testthat::expect_false(run_fixture(flip_t2d = TRUE)$passed)
  fallback <- run_fixture(beta = FALSE)
  testthat::expect_true(fallback$passed)
  testthat::expect_identical(fallback$controls[[1]]$trait, "Lymphocyte_count_zenodo")
})
