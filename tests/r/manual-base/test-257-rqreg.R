# Stata 19 Base Reference Manual — qreg
# https://www.stata.com/manuals/rqreg.pdf
#
# Examples covered:
#   Example 1: twogrp median regression (+ regress and rreg comparison)
#   Example 2: auto median regression
#   Example 3: quantile(.25) and quantile(.75) regressions
#   Example 4: vce(robust) and bsqreg (default 20 and reps(1000))
#   Example 5: sqreg, cross-quantile test/lincom/accumulate, and iqreg

test_that("qreg Ex 1: twogrp conditional median, regress, and rreg comparison", {
  res <- run_manual_example(
    c(
      'use "twogrp.dta"',
      "list",
      "qreg y x",
      "regress y x",
      "rreg y x, genwt(wt)",
      "qreg y x if _n!=5"
    ),
    data = c("twogrp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
  expect_manual_output_match(res, "Raw\\s+sum\\s+of\\s+deviations\\s+78\\.5")
  expect_manual_output_match(res, "Min\\s+sum\\s+of\\s+deviations\\s+55")
  expect_manual_output_match(res, "x\\s+17\\s+18\\.23213\\s+0\\.93\\s+0\\.378\\s+-25\\.04338\\s+59\\.04338")
  expect_manual_output_match(res, "_cons\\s+3\\s+12\\.89207\\s+0\\.23\\s+0\\.822\\s+-26\\.72916\\s+32\\.72916")
  # OLS comparison
  expect_manual_output_match(res, "x\\s+-1\\s+18\\.6794\\s+-0\\.05\\s+0\\.959\\s+-44\\.07477\\s+42\\.07477")
  expect_manual_output_match(res, "_cons\\s+20\\.6\\s+13\\.20833\\s+1\\.56\\s+0\\.157\\s+-9\\.858465\\s+51\\.05847")
  # rreg comparison (tight per-column tolerance matching rreg test)
  expect_manual_row_approx(res, "^\\s*x\\s+", c(18.16597, 2.023114, 8.98, 0.000, 13.50066, 22.83128), tol = c(1e-4, 0.03, 0.15, 1e-4, 0.06, 0.06))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.000003, 1.430558, 1.40, 0.200, -1.298869, 5.298875), tol = c(1e-4, 0.02, 0.03, 0.01, 0.05, 0.05))
  # Dropping outlier _n==5
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+9")
})

test_that("qreg Ex 2-3: auto median, q(.25), and q(.75)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign",
      "qreg price weight length foreign, quantile(.25)",
      "qreg price weight length foreign, quantile(.75)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Ex 2: median
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "Raw sum of deviations", c(71102.5), tol = 0.5)
  expect_manual_row_approx(res, "Min sum of deviations", c(54411.29), tol = 0.5)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.933588, 1.328718, 2.96, 0.004), tol = c(1e-3, 0.05, 0.1, 0.01))
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-41.25191, 45.46469, -0.91, 0.367), tol = c(0.05, 2.0, 0.05, 0.02))
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(3377.771, 885.4198, 3.81, 0.000), tol = c(0.5, 30, 0.2, 0.002))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(344.6489, 5182.394, 0.07, 0.947), tol = c(1.0, 200, 0.05, 0.02))
  # Ex 3: q(.25)
  expect_manual_output_match(res, "\\.25\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(1.831789), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(2209.925), tol = 0.5)
  # Ex 3: q(.75)
  expect_manual_output_match(res, "\\.75\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(9.22291), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-220.7833), tol = 0.1)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(3595.133), tol = 0.5)
})

test_that("qreg Ex 4: vce(robust) and bsqreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign, vce(robust)",
      "set seed 1001",
      "bsqreg price weight length foreign",
      "bsqreg price weight length i.foreign, reps(100)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Robust")
  expect_manual_output_match(res, "bootstrap\\(20\\)")
  expect_manual_output_match(res, "bootstrap\\(100\\)")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.933588), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(3377.771), tol = 0.5)
})

test_that("qreg Ex 5: sqreg, cross-quantile tests, lincom, and iqreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 1001",
      "sqreg price weight length foreign, q(.25 .5 .75) reps(100)",
      "test [q25]weight = [q75]weight",
      "lincom [q75]weight-[q25]weight",
      "quietly test [q25]weight = [q50]weight",
      "quietly test [q25]weight = [q75]weight, accumulate",
      "quietly test [q25]length = [q50]length, accumulate",
      "test [q25]length = [q75]length, accumulate",
      "set seed 1001",
      "iqreg price weight length foreign, q(.25 .75) reps(100) nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Simultaneous\\s+quantile\\s+regression")
  expect_manual_output_match(res, "q25")
  expect_manual_output_match(res, "q50")
  expect_manual_output_match(res, "q75")
  # Exact point estimate of [q75]weight - [q25]weight = 9.22291 - 1.831789 = 7.391121
  expect_manual_row_approx(res, "^\\s*\\(1\\)\\s+", c(7.391121), tol = 1e-3)
  expect_manual_output_match(res, "Interquantile\\s+regression")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(7.391121), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-223.6288), tol = 0.1)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(1385.208), tol = 0.5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(22122.68), tol = 1.0)
})

