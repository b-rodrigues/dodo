# Stata 19 Base Reference Manual — dydx
# https://www.stata.com/manuals/rdydx.pdf
#
# Example 1 fits y = exp(-x/6)*sin(x) on [0, 12.56] with 100 points, plots y,
# estimates the derivative with dydx, plots the relative error, estimates the
# integral with integ, checks against the analytic integral, and plots the
# cumulative integral error:
#   range x 0 12.56 100
#   generate y = exp(-x/6)*sin(x)
#   label variable y "exp(-x/6)*sin(x)"
#   twoway connected y x, connect(i) yline(0)
#   dydx y x, gen(dy)
#   generate dytrue = exp(-x/6)*(cos(x) - sin(x)/6)
#   generate error = abs(dy - dytrue)/dytrue
#   label variable error "Error in derivative estimate"
#   twoway line error x, ylabel(0(.002).006)
#   integ y x, gen(iy)
#   generate iytrue = (36/37)*(1 - exp(-x/6)*(cos(x) + sin(x)/6))
#   display iytrue[_N]
#   display abs(r(integral) - iytrue[_N])/iytrue[_N]
#   generate diff = iy - iytrue
#   label variable diff "Error in integral estimate"
#   twoway line diff x, ylabel(0(5.00e-06).00001)

test_that("dydx: manual example 1 numeric derivative and integral", {
  res <- run_manual_example(
    c(
      "range x 0 12.56 100",
      "generate y = exp(-x/6)*sin(x)",
      'label variable y "exp(-x/6)*sin(x)"',
      "twoway connected y x, connect(i) yline(0)",
      "dydx y x, gen(dy)",
      'display "DY_Y=" r(y)',
      "generate dytrue = exp(-x/6)*(cos(x) - sin(x)/6)",
      "generate error = abs(dy - dytrue)/dytrue",
      'label variable error "Error in derivative estimate"',
      "twoway line error x, ylabel(0(.002).006)",
      "integ y x, gen(iy)",
      'display "IG_N=" r(N_points)',
      'display "IG_I=" r(integral)',
      "generate iytrue = (36/37)*(1 - exp(-x/6)*(cos(x) + sin(x)/6))",
      "display iytrue[_N]",
      "display abs(r(integral) - iytrue[_N])/iytrue[_N]",
      'display "IG_REL=" abs(r(integral) - iytrue[_N])/iytrue[_N]',
      "generate diff = iy - iytrue",
      'label variable diff "Error in integral estimate"',
      "twoway line diff x, ylabel(0(5.00e-06).00001)",
      'display "ERR_1=" error[1]',
      'display "ERR_50=" error[50]',
      'display "ERR_100=" error[100]',
      'display "IY_1=" iy[1]',
      'display "IY_100=" iy[100]',
      'display "DIFF_100=" diff[100]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed manual output from integ and display
  expect_manual_output_match(res, "number of points = 100")
  expect_manual_output_match(res, "integral\\s*=\\s*\\.85316397")
  expect_manual_output_match(res, "^\\s*\\.85315901\\s*$")
  expect_manual_output_match(res, "^\\s*5\\.811e-06\\s*$")

  # Stored results from dydx and integ
  expect_equal(manual_tag(res, "DY_Y"), "y")
  expect_equal(manual_num(res, "IG_N"), 100)
  expect_equal(manual_num(res, "IG_I"), 0.85316397, tolerance = 5e-8)
  expect_equal(manual_num(res, "IG_REL"), 5.811e-06, tolerance = 5e-9)

  # Manual remarks: derivative error is ~0.5% at endpoints and <0.01% in the interior
  expect_equal(manual_num(res, "ERR_1"), 0.00456653, tolerance = 1e-6)
  expect_lt(manual_num(res, "ERR_50"), 1e-4)
  expect_equal(manual_num(res, "ERR_100"), 0.00523439, tolerance = 1e-6)

  # Integral initial value (default initial(0)), final value, and cumulative error
  expect_equal(manual_num(res, "IY_1"), 0, tolerance = 1e-12)
  expect_equal(manual_num(res, "IY_100"), 0.85316397, tolerance = 5e-8)
  expect_equal(manual_num(res, "DIFF_100"), 0.85316397 - 0.85315901, tolerance = 5e-8)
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
