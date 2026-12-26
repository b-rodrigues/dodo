# Stata 19 Base Reference Manual — runtest
# https://www.stata.com/manuals/rruntest.pdf
#
#   use "run1.dta"
#   scatter resid year, connect(l) yline(0) title(Regression residuals)
#   runtest resid, thresh(0)
#   runtest sign, thresh(0)

test_that("runtest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"run1.dta\"",
      "scatter resid year, connect(l) yline(0) title(Regression residuals)",
      "runtest resid, thresh(0)",
      "runtest sign, thresh(0)"
    )
    , data = c("run1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("runtest: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("run1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

