# Stata 19 Base Reference Manual — pkcollapse
# https://www.stata.com/manuals/rpkcollapse.pdf
#
#   use "pkdata.dta"
#   list, sep(0)
#   pkcollapse time conc1 conc2, id(id) stat(auc) keep(seq)
#   list, sep(8) abbrev(10)

test_that("pkcollapse: manual example output", {
  res <- run_manual_example(
    c(
      "use \"pkdata.dta\"",
      "list, sep(0)",
      "pkcollapse time conc1 conc2, id(id) stat(auc) keep(seq)",
      "list, sep(8) abbrev(10)"
    )
    , data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("pkcollapse: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("pkdata")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

