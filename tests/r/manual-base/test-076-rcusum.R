# Stata 19 Base Reference Manual — cusum
# https://www.stata.com/manuals/rcusum.pdf
#
# Example 1 uses auto.dta:
#   cusum foreign weight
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
      "cusum foreign weight, s(none) recast(scatter) mlabel(foreign) mlabp(0)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(
    res,
    "foreign\\s+74\\s+0\\.2973\\s+10\\.30\\s+3\\.963\\s+0\\.000\\s+(2\\.92|3\\.32)\\s+(0\\.064|0\\.469)\\s+(0\\.475|0\\.320)"
  )

  expect_equal(manual_num(res, "CU_N"), 74)
  expect_equal(manual_num(res, "CU_PROP"), 0.2973, tolerance = 5e-5)
  expect_equal(manual_num(res, "CU_L"), 10.30, tolerance = 5e-3)
  expect_equal(manual_num(res, "CU_ZL"), 3.963, tolerance = 5e-4)
  expect_equal(manual_num(res, "CU_PZL"), 0, tolerance = 5e-4)
  # Tie-breaking produces either of the two manual runs for CusumQ.
  q <- manual_num(res, "CU_Q")
  zq <- manual_num(res, "CU_ZQ")
  pzq <- manual_num(res, "CU_PZQ")
  expect_true(abs(q - 2.92) < 0.01 || abs(q - 3.32) < 0.01)
  expect_true(abs(zq - 0.064) < 0.005 || abs(zq - 0.469) < 0.005)
  expect_true(abs(pzq - 0.475) < 0.005 || abs(pzq - 0.320) < 0.005)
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
