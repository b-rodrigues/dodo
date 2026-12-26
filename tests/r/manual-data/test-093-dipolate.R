# Stata 19 Data Management Reference Manual — dipolate
# https://www.stata.com/manuals/dipolate.pdf
#
#   use "ipolxmpl1.dta"
#   list, sep(0)
#   ipolate y x, gen(y1)
#   ipolate y x, gen(y2) epolate
#   list, sep(0)

test_that("dipolate: manual example output", {
  res <- run_manual_example(
    c(
      "use \"ipolxmpl1.dta\"",
      "list, sep(0)",
      "ipolate y x, gen(y1)",
      "ipolate y x, gen(y2) epolate",
      "list, sep(0)"
    )
    , data = c("ipolxmpl1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dipolate: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ipolxmpl1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

