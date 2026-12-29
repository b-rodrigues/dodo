# Stata 19 Item Response Theory Reference Manual — irt grm postestimation
# https://www.stata.com/manuals/irtirtgrmpostestimation.pdf

test_that("IRT manual 010 irt grm postestimation: predict pr, outcome, xb, latent, scores", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "irt grm ta1-ta5",
      "predict theta_eap, latent se(se_eap)",
      "predict theta_map, latent ebmodes",
      "predict p_ta1_0, pr outcome(ta1 0)",
      "predict p_ta1_1, pr outcome(ta1 1)",
      "predict p_ta1_2, pr outcome(ta1 2)",
      "predict p_ta1_3, pr outcome(ta1 #4)",
      "predict p_ta1_alt, pr outcome(2.ta1)",
      "predict p_ta1_marg0, pr marginal outcome(ta1 0)",
      "predict xb_ta1, xb outcome(ta1)",
      "predict xb_ta1_fix, xb conditional(fixedonly) outcome(ta1)",
      "predict sc*, scores",
      "gen double psum = p_ta1_0 + p_ta1_1 + p_ta1_2 + p_ta1_3",
      "quietly summarize psum",
      'display "PSUM_MIN=" %16.12g r(min)',
      'display "PSUM_MAX=" %16.12g r(max)',
      "gen double altdiff = abs(p_ta1_2 - p_ta1_alt)",
      "quietly summarize altdiff",
      'display "ALTDIFF=" %16.12g r(max)',
      "quietly summarize xb_ta1_fix",
      'display "XB_FIX_ABSMAX=" %16.12g max(abs(r(min)), abs(r(max)))',
      "quietly summarize theta_eap",
      'display "EAP_MEAN=" %16.12g r(mean)',
      "gen double ta1_is0 = (ta1 == 0) if !missing(ta1)",
      "quietly summarize ta1_is0",
      'display "EMP0=" %16.12g r(mean)',
      "quietly summarize p_ta1_marg0",
      'display "MARG0=" %16.12g r(mean)'
    ),
    data = "charity"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "ALTDIFF", 0.0, tol = 1e-10)
  # Per manual: GRM xb with fixedonly/marginal is 0
  expect_manual_num_approx(res, "XB_FIX_ABSMAX", 0.0, tol = 1e-10)
  expect_manual_num_approx(res, "EAP_MEAN", 0.0, tol = 0.05)
  expect_manual_num_approx(res, "MARG0", manual_num(res, "EMP0"), tol = 0.02)
})
