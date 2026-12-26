# Stata 19 Base Reference Manual — npregressseries
# https://www.stata.com/manuals/rnpregressseries.pdf
#
#   use "dui.dta"
#   npregress series citations fines
#   describe *_*, fullnames
#   npregress series citations fines, basis(basis)
#   describe basis*, fullnames
#   npregress series citations fines, rescale(rescaled)
#   describe rescaled*, fullnames
#   npregress series citations fines i.csize i.college
#   margins, at(fines=(8 9 10 11))
#   margins, at(fines=(8 9 10 11)) contrast(atcontrast(ar._at) nowald effects)
#   margins csize, dydx(fines)
#   margins csize, at(fines=(8(1)11))

test_that("npregressseries: Ex 1 manual example output", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress series citations fines",
      "describe *_*, fullnames",
      "npregress series citations fines, basis(basis)",
      "describe basis*, fullnames",
      "npregress series citations fines, rescale(rescaled)",
      "describe rescaled*, fullnames"
    ),
    data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic\\s+B-spline\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+500")
  expect_manual_output_match(res, "Criterion:\\s+cross-validation\\s+Number\\s+of\\s+knots\\s+=\\s+3")
  expect_manual_row_approx(
    res,
    "^\\s*fines\\s+",
    c(-8.020769, 0.464836, -17.26, 0.000, -8.931831, -7.109707),
    tol = 1e-4
  )
  # Generated system variable names and labels from Example 1
  expect_manual_output_match(res, "^\\s*__x1rs\\s+double\\s+%10\\.0g\\s+fines rescaled to \\[0,1\\]")
  expect_manual_output_match(res, "^\\s*_x1__b1\\s+double\\s+%10\\.0g\\s+Basis term 1 for fines")
  expect_manual_output_match(res, "^\\s*_x1__b7\\s+double\\s+%10\\.0g\\s+Basis term 7 for fines")
  # Custom basis() and rescale() stubs (no underscore before index)
  expect_manual_output_match(res, "^\\s*basis1\\s+double\\s+%10\\.0g\\s+Basis term 1 for fines")
  expect_manual_output_match(res, "^\\s*basis7\\s+double\\s+%10\\.0g\\s+Basis term 7 for fines")
  expect_manual_output_match(res, "^\\s*rescaled1\\s+double\\s+%10\\.0g\\s+fines rescaled to \\[0,1\\]")
})

test_that("npregressseries: Ex 2 multiple regressors", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress series citations fines i.csize i.college"
    ),
    data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic\\s+B-spline\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+500")
  expect_manual_output_match(res, "Criterion:\\s+cross-validation\\s+Number\\s+of\\s+knots\\s+=\\s+1")
  expect_manual_row_approx(
    res,
    "^\\s*fines\\s+",
    c(-7.787386, 0.2917941, -26.69, 0.000, -8.359292, -7.215481),
    tol = 1e-4
  )
  # Factor covariate average contrasts printed in Example 2
  expect_manual_row_approx(
    res,
    "^\\s*Small\\)\\s+",
    c(4.732592, 0.5087968, 9.30, 0.000, 3.735368, 5.729815),
    tol = 1e-4,
    label = "csize Medium vs Small"
  )
  expect_manual_row_approx(
    res,
    "^\\s*Small\\)\\s+",
    c(10.91757, 0.5350892, 20.40, 0.000, 9.868813, 11.96632),
    tol = 1e-4,
    label = "csize Large vs Small"
  )
  expect_manual_row_approx(
    res,
    "^\\s*Not coll\\.\\.\\)\\s+",
    c(6.514286, 0.5958949, 10.93, 0.000, 5.346353, 7.682218),
    tol = 1e-4,
    label = "college vs Not college"
  )
})

test_that("npregressseries: Ex 3 margins and contrasts at fines", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress series citations fines i.csize i.college",
      "margins, at(fines=(8 9 10 11))",
      "margins, at(fines=(8 9 10 11)) contrast(atcontrast(ar._at) nowald effects)"
    ),
    data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs\\s*=\\s*500")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(49.58234, 1.47392, 33.64, 0.000, 46.69351, 52.47117), tol = 1e-4, label = "_at 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(28.35154, 0.5730302, 49.48, 0.000, 27.22842, 29.47466), tol = 1e-4, label = "_at 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(20.40163, 0.3320855, 61.43, 0.000, 19.75075, 21.0525), tol = 1e-4, label = "_at 3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(14.78085, 0.4297201, 34.40, 0.000, 13.93862, 15.62309), tol = 1e-4, label = "_at 4")

  expect_manual_output_match(res, "Contrasts of predictive margins\\s+Number of obs\\s*=\\s*500")
  expect_manual_row_approx(res, "^\\s*\\(2 vs 1\\)\\s+", c(-21.2308, 1.610261, -13.18, 0.000, -24.38685, -18.07475), tol = 1e-4, label = "2 vs 1")
  expect_manual_row_approx(res, "^\\s*\\(3 vs 2\\)\\s+", c(-7.94991, 0.7085254, -11.22, 0.000, -9.338595, -6.561226), tol = 1e-4, label = "3 vs 2")
  expect_manual_row_approx(res, "^\\s*\\(4 vs 3\\)\\s+", c(-5.620773, 0.5683614, -9.89, 0.000, -6.734741, -4.506806), tol = 1e-4, label = "4 vs 3")
})

test_that("npregressseries: Ex 4 margins by jurisdiction size", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress series citations fines i.csize i.college",
      "margins csize, dydx(fines)",
      "margins csize, at(fines=(8(1)11))"
    ),
    data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs\\s*=\\s*500")
  expect_manual_row_approx(res, "^\\s*Small\\s+", c(-5.992484, 0.4491224, -13.34, 0.000, -6.872747, -5.11222), tol = 1e-4, label = "Small")
  expect_manual_row_approx(res, "^\\s*Medium\\s+", c(-7.740284, 0.4366709, -17.73, 0.000, -8.596144, -6.884425), tol = 1e-4, label = "Medium")
  expect_manual_row_approx(res, "^\\s*Large\\s+", c(-10.20492, 0.564166, -18.09, 0.000, -11.31067, -9.099178), tol = 1e-4, label = "Large")
})

