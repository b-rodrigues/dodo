# Stata 19 Base Reference Manual — bitest
# https://www.stata.com/manuals/rbitest.pdf
#
# Example 1: 15 university students have quick = 1/0; 7 are observed successes.
#   bitest quick == 0.3
#   bitest quick == 0.3, detail
# Manual output:
#   N 15, Observed k 7, Expected k 4.5, Assumed p .30000, Observed p .46667
#   Pr(k >= 7) = 0.131143 (one-sided), Pr(k <= 7) = 0.949987 (one-sided),
#   Pr(k <= 1 or k >= 7) = 0.166410 (two-sided)
#   detail: Pr(k == 7) = 0.081130, Pr(k == 2) = 0.091560, Pr(k == 1) = 0.030520
#
# Example 2:
#   bitesti 2500000 36 .00001
# Manual output: N 2,500,000, Observed k 36, Expected k 25,
#   Assumed p 0.00001, Observed p 0.00001
#   Pr(k >= 36) = 0.022458, Pr(k <= 36) = 0.985448,
#   Pr(k <= 14 or k >= 36) = 0.034859

manual_quick_df <- function() {
  # 15 students, 7 observed successes and 8 failures (order not shown in manual).
  data.frame(quick = c(rep(1, 7), rep(0, 8)))
}

manual_bitest_script <- function() {
  c(
    'use "quick.dta", clear',
    "bitest quick == 0.3",
    'display "B_N=" r(N)',
    'display "B_K=" r(k)',
    'display "B_PP=" r(P_p)',
    'display "B_PL=" r(p_l)',
    'display "B_PU=" r(p_u)',
    'display "B_P=" r(p)',
    'display "B_KOPP=" r(k_opp)',
    "bitest quick == 0.3, detail",
    'display "D_PK=" r(P_k)',
    'display "D_POPPK=" r(P_oppk)',
    'display "D_KNOPP=" r(k_nopp)',
    'display "D_PNOPPK=" r(P_noppk)',
    "bitesti 2500000 36 .00001",
    'display "I_N=" r(N)',
    'display "I_K=" r(k)',
    'display "I_PP=" r(P_p)',
    'display "I_PL=" r(p_l)',
    'display "I_PU=" r(p_u)',
    'display "I_P=" r(p)'
  )
}

test_that("bitest: manual examples 1 and 2 binomial probability tests", {
  res <- run_do_string(
    manual_bitest_script(),
    input_df = manual_quick_df(),
    input_name = "quick.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1 printed table and p-values.
  expect_manual_output_match(res, "quick\\s+15\\s+7\\s+4\\.5\\s+0\\.30000\\s+0\\.46667")
  expect_manual_output_match(res, "Pr\\(k >= 7\\)\\s*=\\s*0\\.131143")
  expect_manual_output_match(res, "Pr\\(k <= 7\\)\\s*=\\s*0\\.949987")
  expect_manual_output_match(res, "Pr\\(k <= 1 or k >= 7\\)\\s*=\\s*0\\.166410")

  # Example 1 detail output.
  expect_manual_output_match(res, "Pr\\(k == 7\\)\\s*=\\s*0\\.081130")
  expect_manual_output_match(res, "Pr\\(k == 2\\)\\s*=\\s*0\\.091560")
  expect_manual_output_match(res, "Pr\\(k == 1\\)\\s*=\\s*0\\.030520")

  # Example 1 stored results.
  expect_equal(manual_num(res, "B_N"), 15)
  expect_equal(manual_num(res, "B_K"), 7)
  expect_equal(manual_num(res, "B_PP"), 0.3)
  expect_equal(manual_num(res, "B_PL"), 0.949987, tolerance = 5e-7)
  expect_equal(manual_num(res, "B_PU"), 0.131143, tolerance = 5e-7)
  expect_equal(manual_num(res, "B_P"), 0.166410, tolerance = 5e-7)
  expect_equal(manual_num(res, "B_KOPP"), 1)
  expect_equal(manual_num(res, "D_PK"), 0.081130, tolerance = 5e-7)
  expect_equal(manual_num(res, "D_POPPK"), 0.030520, tolerance = 5e-7)
  expect_equal(manual_num(res, "D_KNOPP"), 2)
  expect_equal(manual_num(res, "D_PNOPPK"), 0.091560, tolerance = 5e-7)

  # Example 2 printed output.
  expect_manual_output_match(res, "2,500,000\\s+36\\s+25\\s+0\\.00001\\s+0\\.00001")
  expect_manual_output_match(res, "Pr\\(k >= 36\\)\\s*=\\s*0\\.022458")
  expect_manual_output_match(res, "Pr\\(k <= 36\\)\\s*=\\s*0\\.985448")
  expect_manual_output_match(res, "Pr\\(k <= 14 or k >= 36\\)\\s*=\\s*0\\.034859")

  # Example 2 stored results.
  expect_equal(manual_num(res, "I_N"), 2500000)
  expect_equal(manual_num(res, "I_K"), 36)
  expect_equal(manual_num(res, "I_PP"), 0.00001)
  expect_equal(manual_num(res, "I_PU"), 0.022458, tolerance = 5e-7)
  expect_equal(manual_num(res, "I_PL"), 0.985448, tolerance = 5e-7)
  expect_equal(manual_num(res, "I_P"), 0.034859, tolerance = 5e-7)
})

test_that("bitest: R oracle reproduces exact binomial p-values for manual examples", {
  # Example 1: N=15, k=7, p=0.3.
  expect_equal(pbinom(6, 15, 0.3, lower.tail = FALSE), 0.131143, tolerance = 5e-7)
  expect_equal(pbinom(7, 15, 0.3), 0.949987, tolerance = 5e-7)
  expect_equal(binom.test(7, 15, 0.3)$p.value, 0.166410, tolerance = 5e-7)
  expect_equal(dbinom(7, 15, 0.3), 0.081130, tolerance = 5e-7)
  expect_equal(dbinom(2, 15, 0.3), 0.091560, tolerance = 5e-7)
  expect_equal(dbinom(1, 15, 0.3), 0.030520, tolerance = 5e-7)

  # Two-sided definition: Pr(k <= 1 or k >= 7), using k = 1 as opposite extreme.
  two_sided <- sum(dbinom(0:1, 15, 0.3)) + sum(dbinom(7:15, 15, 0.3))
  expect_equal(two_sided, 0.166410, tolerance = 5e-7)

  # Example 2: N=2,500,000, k=36, p=0.00001.
  expect_equal(2500000 * 0.00001, 25)
  expect_equal(pbinom(35, 2500000, 0.00001, lower.tail = FALSE), 0.022458, tolerance = 5e-7)
  expect_equal(pbinom(36, 2500000, 0.00001), 0.985448, tolerance = 5e-7)
  expect_equal(
    sum(dbinom(0:14, 2500000, 0.00001)) + sum(dbinom(36:2500000, 2500000, 0.00001)),
    0.034859,
    tolerance = 5e-7
  )
})
