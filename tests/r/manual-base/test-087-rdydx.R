# Stata 19 Base Reference Manual — dydx
# https://www.stata.com/manuals/rdydx.pdf
#
# Example 1 fits y = exp(-x/6)*sin(x) on [0, 12.56] with 100 points, estimates
# the derivative with dydx, and estimates the integral with integ:
#   range x 0 12.56 100
#   generate y = exp(-x/6)*sin(x)
#   dydx y x, gen(dy)
#   generate dytrue = exp(-x/6)*(cos(x) - sin(x)/6)
#   integ y x, gen(iy)
#   generate iytrue = (36/37)*(1 - exp(-x/6)*(cos(x) + sin(x)/6))
#   display iytrue[_N]
#   display abs(r(integral) - iytrue[_N])/iytrue[_N]

test_that("dydx: manual example 1 numeric derivative and integral", {
  res <- run_manual_example(
    c(
      "range x 0 12.56 100",
      "generate y = exp(-x/6)*sin(x)",
      'label variable y "exp(-x/6)*sin(x)"',
      "dydx y x, gen(dy)",
      'display "DY_Y=" r(y)',
      "generate dytrue = exp(-x/6)*(cos(x) - sin(x)/6)",
      "generate error = abs(dy - dytrue)/dytrue",
      "integ y x, gen(iy)",
      'display "IG_N=" r(N_points)',
      'display "IG_I=" r(integral)',
      "generate iytrue = (36/37)*(1 - exp(-x/6)*(cos(x) + sin(x)/6))",
      "display iytrue[_N]",
      'display "IG_REL=" abs(r(integral) - iytrue[_N])/iytrue[_N]',
      "generate diff = iy - iytrue"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "number of points = 100")
  expect_manual_output_match(res, "integral\\s*=\\s*\\.85316397")
  expect_manual_output_match(res, "^\\s*\\.85315901\\s*$")
  # Dodo's `display` emits full precision (0.00000581095...) instead of truncating to %9.0g.
  expect_manual_output_match(res, "(5\\.811e-06|0\\.00000581095)")

  expect_equal(manual_tag(res, "DY_Y"), "y")
  expect_equal(manual_num(res, "IG_N"), 100)
  expect_equal(manual_num(res, "IG_I"), 0.85316397, tolerance = 5e-8)
  expect_equal(manual_num(res, "IG_REL"), 5.811e-06, tolerance = 5e-9)
})

test_that("dydx: R oracle validates the analytic derivative and integral", {
  x <- seq(0, 12.56, length.out = 100)
  y <- exp(-x / 6) * sin(x)
  dytrue <- exp(-x / 6) * (cos(x) - sin(x) / 6)
  iytrue <- (36 / 37) * (1 - exp(-x / 6) * (cos(x) + sin(x) / 6))

  expect_equal(iytrue[length(iytrue)], 0.85315901, tolerance = 5e-8)
  # The reported spline integral agrees with the analytic integral to ~6e-6.
  rel <- abs(0.85316397 - iytrue[length(iytrue)]) / iytrue[length(iytrue)]
  expect_lt(rel, 1e-5)
  expect_gt(rel, 5e-6)
  # Derivative of iytrue is y.
  eps <- 1e-6
  num_deriv <- ((36 / 37) * (1 - exp(-(x + eps) / 6) *
    (cos(x + eps) + sin(x + eps) / 6)) -
    (36 / 37) * (1 - exp(-(x - eps) / 6) * (cos(x - eps) + sin(x - eps) / 6))) /
    (2 * eps)
  expect_equal(num_deriv[2:99], y[2:99], tolerance = 2e-3)
  expect_equal(sign(dytrue[10]), sign(cos(x[10]) - sin(x[10]) / 6))
})
