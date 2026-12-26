# Stata 19 Data Management Reference Manual — range
# https://www.stata.com/manuals/drange.pdf
#
# Example 1:
#   range x 0 12.56 100
#   generate y = exp(-x/6)*sin(x)
#   scatter y x, yline(0) ytitle(y = exp(-x/6) sin(x))
#
# Example 2:
#   clear
#   range theta 0 2*_pi 400
#   generate r = 2*sin(2*theta)
#   generate y = r*sin(theta)
#   generate x = r*cos(theta)
#   line y x, c(l) m(i) yline(0) xline(0) aspectratio(1)

test_that("drange: manual example 1 generates the 0 to 12.56 sequence", {
  res <- run_manual_example(c(
    "range x 0 12.56 100",
    "generate y = exp(-x/6)*sin(x)",
    "scatter y x, yline(0) ytitle(y = exp(-x/6) sin(x))",
    "display \"N=\" _N",
    "display \"X1=\" x[1]",
    "display \"X50=\" x[50]",
    "display \"X100=\" x[100]"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Number of observations \\(_N\\) was 0, now 100\\.\\)|Number of observations \\(_N\\) was 0, now 100")
  expect_identical(manual_num(res, "N"), 100)
  expect_equal(manual_num(res, "X1"), 0)
  expect_equal(manual_num(res, "X50"), 49 * 12.56 / 99, tolerance = 1e-6)
  expect_equal(manual_num(res, "X100"), 12.56, tolerance = 1e-6)
})

test_that("drange: manual example 2 generates the polar curve sequence", {
  res <- run_manual_example(c(
    "clear",
    "range theta 0 2*_pi 400",
    "generate r = 2*sin(2*theta)",
    "generate y = r*sin(theta)",
    "generate x = r*cos(theta)",
    "line y x, c(l) m(i) yline(0) xline(0) aspectratio(1)",
    "display \"N=\" _N",
    "display \"T1=\" theta[1]",
    "display \"T400=\" theta[400]"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Number of observations \\(_N\\) was 0, now 400\\.\\)|Number of observations \\(_N\\) was 0, now 400")
  expect_identical(manual_num(res, "N"), 400)
  expect_equal(manual_num(res, "T1"), 0)
  expect_equal(manual_num(res, "T400"), 2 * pi, tolerance = 1e-4)
})
