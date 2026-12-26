# Stata 19 Data Management Reference Manual — dcompare
# https://www.stata.com/manuals/dcompare.pdf
#
#   use "fullauto.dta"
#   compare rep77 rep78

test_that("dcompare: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "compare rep77 rep78"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcompare: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fullauto")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

