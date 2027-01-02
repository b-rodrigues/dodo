# Stata 19 Survival Analysis Reference Manual — sts generate
# https://www.stata.com/manuals/ststsgenerate.pdf
#
# Note: The sts generate manual entry contains no standalone worked examples;
# its Remarks and examples section points to [ST] sts (ststs.pdf). This file
# covers the sts generate examples from [ST] sts on stan3.dta and drugtr.dta.
# (In [ST] sts Example 1, pdftotext dropped underscores in `surv_by_drug` and
# `haz_by_drug`; valid Stata names are used here.)

test_that("ST manual 035 sts generate: [ST] sts stan3.dta example matches manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset, noshow',
      'display "GEN_BEGIN"',
      'sts gen survf = s',
      'sort t1',
      'list t1 survf in 1/10',
      'display "EXTRA_BEGIN"',
      'sts gen se_s = se(s) lb_s = lb(s) ub_s = ub(s) f_s = f na_s = na se_na = se(na) lb_na = lb(na) ub_na = ub(na) h_s = h n_s = n d_s = d',
      'list t1 survf se_s lb_s ub_s f_s na_s n_s d_s in 1/10'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  gn <- manual_section(res, "GEN_BEGIN", "EXTRA_BEGIN")
  expect_manual_row_approx(gn, "^\\s*1\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "stan3 row 1")
  expect_manual_row_approx(gn, "^\\s*2\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "stan3 row 2")
  expect_manual_row_approx(gn, "^\\s*3\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "stan3 row 3")
  expect_manual_row_approx(gn, "^\\s*4\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "stan3 row 4")
  expect_manual_row_approx(gn, "^\\s*5\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 5")
  expect_manual_row_approx(gn, "^\\s*6\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 6")
  expect_manual_row_approx(gn, "^\\s*7\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 7")
  expect_manual_row_approx(gn, "^\\s*8\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 8")
  expect_manual_row_approx(gn, "^\\s*9\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 9")
  expect_manual_row_approx(gn, "^\\s*10\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "stan3 row 10")

  # Cross-check generated columns against [ST] sts list printed values at t=1 and t=2
  ex <- manual_section(res, "EXTRA_BEGIN")
  expect_manual_row_approx(ex, "^\\s*1\\.\\s+", c(1, 0.9903, 0.0097, 0.9331, 0.9986, 0.0097, 0.0097, 103, 1), tol = 5e-4, label = "extra t=1")
  expect_manual_row_approx(ex, "^\\s*5\\.\\s+", c(2, 0.9612, 0.0190, 0.8998, 0.9852, 0.0388), tol = 5e-4, label = "extra t=2")
})

test_that("ST manual 035 sts generate: [ST] sts Example 1 drugtr.dta", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "GEN_BEGIN"',
      'sts gen surv = s',
      'sts gen surv_by_drug = s, by(drug)',
      'sts gen haz = na',
      'sts gen haz_by_drug = na, by(drug)',
      'summarize surv surv_by_drug haz haz_by_drug'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  gn <- manual_section(res, "GEN_BEGIN")
  expect_manual_row_approx(gn, "^\\s*surv\\s+", 48, tol = 0, label = "surv obs")
  expect_manual_row_approx(gn, "^\\s*surv_by_drug\\s+", 48, tol = 0, label = "surv_by_drug obs")
  expect_manual_row_approx(gn, "^\\s*haz\\s+", 48, tol = 0, label = "haz obs")
  expect_manual_row_approx(gn, "^\\s*haz_by_drug\\s+", 48, tol = 0, label = "haz_by_drug obs")
})
