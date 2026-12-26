# Stata 19 Data Management Reference Manual — dicd10
# https://www.stata.com/manuals/dicd10.pdf
#
#   use "australia10.dta"
#   list in 1/10, sepby(cause) noobs
#   icd10 check cause, generate(prob)
#   drop prob
#   icd10 check cause, generate(prob) year(2010)

test_that("dicd10: manual example output", {
  res <- run_manual_example(
    c(
      "use \"australia10.dta\"",
      "list in 1/10, sepby(cause) noobs",
      "icd10 check cause, generate(prob)",
      "drop prob",
      "icd10 check cause, generate(prob) year(2010)"
    )
    , data = c("australia10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dicd10: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("australia10")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

