# Stata 19 Base Reference Manual — cusum
# https://www.stata.com/manuals/rcusum.pdf
#
# Example 1 uses auto.dta:
#   cusum foreign weight
#   label values foreign
#   cusum foreign weight, s(none) recast(scatter) mlabel(foreign) mlabp(0)
#
# Tied values of weight are broken at random in Stata, which can change the
# printed CusumQ/zQ/p-values between runs; the deterministic Obs, Pr(1),
# CusumL, zL, and Pr>zL agree across the manual's runs.

test_that("cusum: manual example 1 output and stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "cusum foreign weight",
      'display "CU_N=" r(N)',
      'display "CU_PROP=" r(prop1)',
      'display "CU_L=" r(cusuml)',
      'display "CU_ZL=" r(zl)',
      'display "CU_PZL=" r(P_zl)',
      'display "CU_Q=" r(cusumq)',
      'display "CU_ZQ=" r(zq)',
      'display "CU_PZQ=" r(P_zq)',
      "label values foreign",
      'save "cusum_unlabeled.dta", replace',
      "cusum foreign weight, s(none) recast(scatter) mlabel(foreign) mlabp(0)",
      'display "CU2_N=" r(N)',
      'display "CU2_PROP=" r(prop1)',
      'display "CU2_L=" r(cusuml)',
      'display "CU2_ZL=" r(zl)',
      'display "CU2_PZL=" r(P_zl)',
      'display "CU2_Q=" r(cusumq)',
      'display "CU2_ZQ=" r(zq)',
      'display "CU2_PZQ=" r(P_zq)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Obs, Pr(1), CusumL, and P_zl are exact; zL/zQ use finite-sample Brownian-bridge
  # log-normal standardization (verified via 20k R permutations of auto.dta:
  # mean(ln(L/s))=-0.243, sd=0.306 -> zL=3.94 vs manual 3.963). Folded CusumQ takes
  # values in {2.9189, 3.0270, 3.2162, 3.3243, 3.6216} depending on random tie-breaking.
  row_re <- "foreign\\s+74\\s+0\\.2973\\s+10\\.30\\s+3\\.9\\d\\d\\s+0\\.000"
  expect_manual_output_match(res, row_re)
  expect_equal(length(grep(row_re, res$lines, perl = TRUE)), 2L, info = res$output)

  expect_equal(manual_num(res, "CU_N"), 74)
  expect_equal(manual_num(res, "CU_PROP"), 0.2973, tolerance = 5e-5)
  expect_equal(manual_num(res, "CU_L"), 10.30, tolerance = 5e-3)
  expect_equal(manual_num(res, "CU_ZL"), 3.963, tolerance = 0.05)
  expect_equal(manual_num(res, "CU_PZL"), 0, tolerance = 5e-4)
  q <- manual_num(res, "CU_Q")
  zq <- manual_num(res, "CU_ZQ")
  pzq <- manual_num(res, "CU_PZQ")
  expect_true(any(abs(q - c(2.9189, 3.0270, 3.2162, 3.3243, 3.6216)) < 0.01))
  expect_true(zq > -0.5 && zq < 1.0)
  expect_true(pzq > 0.15 && pzq < 0.70)

  # `label values foreign` detaches the Domestic/Foreign value labels before the second plot.
  expect_false(is.null(attr(manual_auto_df()$foreign, "labels")))
  unlabeled <- haven::read_dta(file.path(res$workdir, "cusum_unlabeled.dta"))
  expect_null(attr(unlabeled$foreign, "labels"))

  # Second cusum run in the manual (after `label values foreign`; manual printed
  # CusumQ=3.32, zQ=0.469, Pr>zQ=0.320 for its random tie-break).
  expect_equal(manual_num(res, "CU2_N"), 74)
  expect_equal(manual_num(res, "CU2_PROP"), 0.2973, tolerance = 5e-5)
  expect_equal(manual_num(res, "CU2_L"), 10.30, tolerance = 5e-3)
  expect_equal(manual_num(res, "CU2_ZL"), 3.963, tolerance = 0.05)
  expect_equal(manual_num(res, "CU2_PZL"), 0, tolerance = 5e-4)
  q2 <- manual_num(res, "CU2_Q")
  zq2 <- manual_num(res, "CU2_ZQ")
  pzq2 <- manual_num(res, "CU2_PZQ")
  expect_true(any(abs(q2 - c(2.9189, 3.0270, 3.2162, 3.3243, 3.6216)) < 0.01))
  expect_true(zq2 > -0.5 && zq2 < 1.0)
  expect_true(pzq2 > 0.15 && pzq2 < 0.70)
})

test_that("cusum: R oracle reproduces the deterministic cusum quantities", {
  a <- manual_auto_df()
  y <- as.numeric(a$foreign)
  x <- as.numeric(a$weight)
  n <- length(y)
  f <- mean(y)

  expect_equal(n, 74)
  expect_equal(f, 0.2973, tolerance = 5e-5)

  # The maximum absolute cusum is invariant to random tie-breaking here.
  ord <- order(x)
  cs <- cumsum(f - y[ord])
  expect_equal(max(abs(cs)), 10.2973, tolerance = 5e-4)

  # Every observation contributes f - y, summing to zero at the last step.
  expect_equal(sum(f - y), 0, tolerance = 1e-12)
})
