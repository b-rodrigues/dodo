# Stata 19 Base Reference Manual — pkexamine
# https://www.stata.com/manuals/rpkexamine.pdf
#
#   use "auc.dta"
#   list, abbrev(14)
#   pkexamine time concentration, graph
#   pkexamine time concentration, fit(7)
#   pkexamine time concentration, fit(7) graph line

test_that("pkexamine: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auc.dta\"",
      "list, abbrev(14)",
      "pkexamine time concentration, graph",
      "pkexamine time concentration, fit(7)",
      "pkexamine time concentration, fit(7) graph line"
    )
    , data = c("auc")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("pkexamine: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auc")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

