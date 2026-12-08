testthat::test_that("the seismicGWAS README example reproduces the recorded output", {
  root <- normalizePath(testthat::test_path("..", ".."))
  actual_path <- tempfile(fileext = ".tsv")
  qc_path <- tempfile(fileext = ".json")
  on.exit(unlink(c(actual_path, qc_path)), add = TRUE)

  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(c(file.path(root, "workflow", "scripts", "package_example.R"),
              actual_path, qc_path))
  )
  testthat::expect_identical(status, 0L)
  actual <- data.table::fread(actual_path)
  expected <- data.table::fread(file.path(root, "results", "core", "qc", "package_example.tsv"))
  testthat::expect_equal(actual, expected, tolerance = 1e-10)
  testthat::expect_true(file.exists(qc_path))
})
