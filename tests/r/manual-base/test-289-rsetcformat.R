# Stata 19 Base Reference Manual — setcformat
# https://www.stata.com/manuals/rsetcformat.pdf
#
#   use "auto.dta"
#   regress mpg weight displacement
#   set cformat %9.2f
#   regress mpg weight displacement
#   regress mpg weight displacement, cformat(%9.3f)
#   set cformat
#   regress mpg weight displacement

test_that("setcformat: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg weight displacement",
      "set cformat %9.2f",
      "regress mpg weight displacement",
      "regress mpg weight displacement, cformat(%9.3f)",
      "set cformat",
      "regress mpg weight displacement"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1595\\.40969\\s+2\\s+797\\.704846\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+848\\.049768\\s+71\\s+11\\.9443629\\s+R-squared\\s+=\\s+0\\.6529")
  expect_manual_output_match(res, "weight\\s+-\\.0065671\\s+\\.0011662\\s+-5\\.63\\s+0\\.000\\s+-\\.0088925\\s+-\\.0042417")
  expect_manual_output_match(res, "displacement\\s+\\.0052808\\s+\\.0098696\\s+0\\.54\\s+0\\.594\\s+-\\.0143986\\s+\\.0249602")
})

test_that("setcformat: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

