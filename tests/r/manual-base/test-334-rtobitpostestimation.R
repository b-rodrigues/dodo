# Stata 19 Base Reference Manual — tobitpostestimation
# https://www.stata.com/manuals/rtobitpostestimation.pdf
#
#   use "mroz87.dta"
#   tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)
#   margins, dydx(wedyrs) predict(ystar(0,.))
#   margins, dydx(wedyrs) predict(ystar(0,.)) at(wedyrs=(8(1)17))

test_that("tobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"mroz87.dta\"",
      "tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)",
      "margins, dydx(wedyrs) predict(ystar(0,.))",
      "margins, dydx(wedyrs) predict(ystar(0,.)) at(wedyrs=(8(1)17))"
    )
    , data = c("mroz87")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx (1e-3): last-digit tobit MLE / delta-method rounding vs Stata.
  expect_manual_row_approx(res, "Log likelihood\\s*=\\s*", c(-3819.0946), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*wedyrs\\s+", c(80.64541, 21.58318), tol = 1e-3)
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+753")
  expect_manual_row_approx(res, "^\\s*wedyrs\\s+", c(47.47306, 12.6214), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(39.58775, 8.432006, 4.69, 0.000, 23.06132, 56.11418), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*2\\s+", c(41.4497, 9.421414), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*5\\s+", c(46.97371, 12.37208), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*10\\s+", c(55.63887, 16.8639, 3.30, 0.001, 22.58624, 88.6915), tol = 1e-3)
})

