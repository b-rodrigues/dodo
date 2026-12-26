# Stata 19 Data Management Reference Manual — obs
# https://www.stata.com/manuals/dobs.pdf
#
# Example 1:
#   drop _all
#   set obs 100
#   generate x = _n
#   generate y = x^2
#   scatter y x
#
# Example 2:
#   local np1 = _N + 1
#   set obs `np1'
# or:
#   set obs `=_N + 1'

test_that("dobs: manual example 1 creates 100 observations for x and x^2", {
  res <- run_manual_example(c(
    "drop _all",
    "set obs 100",
    "generate x = _n",
    "generate y = x^2",
    "scatter y x",
    "display \"N=\" _N",
    "display \"X1=\" x[1]",
    "display \"X100=\" x[100]",
    "display \"Y100=\" y[100]"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Number of observations \\(_N\\) was 0, now 100\\.\\)|Number of observations \\(_N\\) was 0, now 100")
  expect_identical(manual_num(res, "N"), 100)
  expect_identical(manual_num(res, "X1"), 1)
  expect_identical(manual_num(res, "X100"), 100)
  expect_identical(manual_num(res, "Y100"), 10000)
})

test_that("dobs: manual example 2 appends one observation using local macro", {
  res <- run_manual_example(c(
    "drop _all",
    "set obs 5",
    "local np1 = _N + 1",
    "set obs `np1'",
    "display \"N1=\" _N",
    "set obs `=_N + 1'",
    "display \"N2=\" _N"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "N1"), 6)
  expect_identical(manual_num(res, "N2"), 7)
  expect_manual_output_match(res, "\\(Number of observations \\(_N\\) was 5, now 6\\.\\)|Number of observations \\(_N\\) was 5, now 6")
  expect_manual_output_match(res, "\\(Number of observations \\(_N\\) was 6, now 7\\.\\)|Number of observations \\(_N\\) was 6, now 7")
})
