# Stata 19 Data Management Reference Manual — dimportexcel
# https://www.stata.com/manuals/dimportexcel.pdf
#
#   use "auto.dta"
#   export excel auto, firstrow(variables)
#   import excel auto.xlsx, firstrow clear
#   describe
#   import excel auto.xlsx, cellrange(:D70) firstrow clear
#   describe
#   use "auto.dta", clear
#   export excel auto.xls
#   export excel make mpg weight using auto, replace

test_that("dimportexcel: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "export excel auto, firstrow(variables)",
      "import excel auto.xlsx, firstrow clear",
      "describe",
      "import excel auto.xlsx, cellrange(:D70) firstrow clear",
      "describe",
      "use \"auto.dta\", clear",
      "export excel auto.xls",
      "export excel make mpg weight using auto, replace"
    )
    , 
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportexcel: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

