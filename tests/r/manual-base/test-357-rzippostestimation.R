# Stata 19 Base Reference Manual — zippostestimation
# https://www.stata.com/manuals/rzippostestimation.pdf
#
# Covers every runnable offline example and documented predict/margins option:
#   Example 1 — Obtaining predicted counts on fish.dta (p. 5):
#     use "fish.dta"
#     zip count persons livebait, inflate(child camper)
#     predict numfish
#     summarize numfish
#   Example 2 — Obtaining predicted probabilities on fish.dta (p. 5):
#     predict pr, pr
#     predict pr0, pr(0)
#     list pr pr0 in 1
#     predict pr_catch, pr(1,.)
#     gen pr0b = 1-pr_catch
#   Additional documented predict statistics & formulas (pp. 2–3, 6):
#     ir, pr(1), pr(0,1), xb, stdp, scores (MLE sum-to-zero check)
#     and exact identities:
#       n == (1 - pr) * exp(xb)
#       pr(0) == pr + (1 - pr) * exp(-exp(xb))
#       pr(1) == (1 - pr) * exp(xb) * exp(-exp(xb))
#       pr(0,1) == pr(0) + pr(1)
#       pr(0) + pr(1,.) == 1
#       ir == n (no offset)
#   Documented margins options (p. 4):
#     margins (default n), margins, predict(pr), margins, predict(pr(0))

test_that("zippostestimation: Example 1 & Example 2 — predicted counts and probabilities on fish.dta (p. 5)", {
  res <- run_manual_example(
    c(
      'use "fish.dta", clear',
      "zip count persons livebait, inflate(child camper)",
      'display "===EX1==="',
      "predict numfish",
      "summarize numfish",
      'display "SUM_N=" r(N)',
      'display "SUM_MEAN=" r(mean)',
      'display "SUM_SD=" r(sd)',
      'display "SUM_MIN=" r(min)',
      'display "SUM_MAX=" r(max)',
      'display "===EX2==="',
      "predict pr, pr",
      "predict pr0, pr(0)",
      "list pr pr0 in 1",
      'display "PR_1=" pr[1]',
      'display "PR0_1=" pr0[1]',
      "predict pr_catch, pr(1,.)",
      "gen pr0b = 1-pr_catch",
      'display "PR0B_1=" pr0b[1]',
      "gen double diff_pr0 = abs(pr0 - pr0b)",
      "quietly summarize diff_pr0",
      'display "MAX_DIFF_PR0=" r(max)',
      "count if pr0 < pr - 1e-12",
      'display "N_PR0_LT_PR=" r(N)'
    ),
    data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: predicted counts (p. 5)
  expect_manual_output_match(res, "\\(option n assumed; predicted number of events\\)")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\. dev\\.\\s+Min\\s+Max")
  expect_manual_row_approx(res, "^\\s*numfish\\s+", c(250, 2.770999, 3.269588, 0.079269, 13.55015), tol = 1e-4, label = "summarize numfish")
  expect_equal(manual_num(res, "SUM_N"), 250)
  expect_equal(manual_num(res, "SUM_MEAN"), 2.770999, tolerance = 1e-5)
  expect_equal(manual_num(res, "SUM_SD"), 3.269588, tolerance = 1e-5)
  expect_equal(manual_num(res, "SUM_MIN"), 0.079269, tolerance = 1e-5)
  expect_equal(manual_num(res, "SUM_MAX"), 13.55015, tolerance = 1e-4)

  # Example 2: predicted probabilities (p. 5)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(0.3793549, 0.8609267), tol = 1e-5, label = "list pr pr0 in 1")
  expect_equal(manual_num(res, "PR_1"), 0.3793549, tolerance = 1e-5)
  expect_equal(manual_num(res, "PR0_1"), 0.8609267, tolerance = 1e-5)
  expect_equal(manual_num(res, "PR0B_1"), 0.8609267, tolerance = 1e-5)
  expect_equal(manual_num(res, "MAX_DIFF_PR0"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "N_PR0_LT_PR"), 0)
})

test_that("zippostestimation: documented predict options (ir, pr(n), pr(a,b), xb, stdp, scores) and formulas (pp. 2–3, 6)", {
  res <- run_manual_example(
    c(
      'use "fish.dta", clear',
      "quietly zip count persons livebait, inflate(child camper)",
      "predict p_n, n",
      "predict p_ir, ir",
      "predict p_pr, pr",
      "predict p_pr0, pr(0)",
      "predict p_pr1, pr(1)",
      "predict p_pr01, pr(0,1)",
      "predict p_pr1p, pr(1,.)",
      "predict p_xb, xb",
      "predict p_stdp, stdp",
      "predict sc*, scores",
      "gen double d_ir = abs(p_ir - p_n)",
      "gen double d_n = abs(p_n - (1 - p_pr)*exp(p_xb))",
      "gen double d_pr0 = abs(p_pr0 - (p_pr + (1 - p_pr)*exp(-exp(p_xb))))",
      "gen double d_pr1 = abs(p_pr1 - (1 - p_pr)*exp(p_xb)*exp(-exp(p_xb)))",
      "gen double d_pr01 = abs(p_pr01 - (p_pr0 + p_pr1))",
      "gen double d_sum1 = abs(p_pr0 + p_pr1p - 1)",
      "quietly summarize d_ir",
      'display "D_IR=" r(max)',
      "quietly summarize d_n",
      'display "D_N=" r(max)',
      "quietly summarize d_pr0",
      'display "D_PR0=" r(max)',
      "quietly summarize d_pr1",
      'display "D_PR1=" r(max)',
      "quietly summarize d_pr01",
      'display "D_PR01=" r(max)',
      "quietly summarize d_sum1",
      'display "D_SUM1=" r(max)',
      "quietly summarize p_stdp",
      'display "STDP_N=" r(N)',
      'display "STDP_MIN=" r(min)',
      "quietly summarize sc1",
      'display "SC1_N=" r(N)',
      'display "SC1_SUM=" r(sum)',
      "quietly summarize sc2",
      'display "SC2_N=" r(N)',
      'display "SC2_SUM=" r(sum)'
    ),
    data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "D_IR"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_N"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_PR0"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_PR1"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_PR01"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_SUM1"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "STDP_N"), 250)
  expect_true(is.finite(manual_num(res, "STDP_MIN")) && manual_num(res, "STDP_MIN") > 0)
  expect_equal(manual_num(res, "SC1_N"), 250)
  expect_equal(manual_num(res, "SC2_N"), 250)
  expect_equal(manual_num(res, "SC1_SUM"), 0, tolerance = 1e-3)
  expect_equal(manual_num(res, "SC2_SUM"), 0, tolerance = 1e-3)
})

test_that("zippostestimation: margins after zip matches sample mean of predictions (p. 4)", {
  res <- run_manual_example(
    c(
      'use "fish.dta", clear',
      "quietly zip count persons livebait, inflate(child camper)",
      "predict p_n, n",
      "predict p_pr, pr",
      "predict p_pr0, pr(0)",
      "quietly summarize p_n",
      'display "MEAN_N=" r(mean)',
      "quietly summarize p_pr",
      'display "MEAN_PR=" r(mean)',
      "quietly summarize p_pr0",
      'display "MEAN_PR0=" r(mean)',
      "margins",
      "matrix _B = r(b)",
      'display "M_N=" _B[1,1]',
      "margins, predict(pr)",
      "matrix _B = r(b)",
      'display "M_PR=" _B[1,1]',
      "margins, predict(pr(0))",
      "matrix _B = r(b)",
      'display "M_PR0=" _B[1,1]'
    ),
    data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "M_N"), manual_num(res, "MEAN_N"), tolerance = 1e-5)
  expect_equal(manual_num(res, "M_PR"), manual_num(res, "MEAN_PR"), tolerance = 1e-5)
  expect_equal(manual_num(res, "M_PR0"), manual_num(res, "MEAN_PR0"), tolerance = 1e-5)
})
