# Stata 19 Item Response Theory Reference Manual — irt rsm postestimation
# https://www.stata.com/manuals/irtirtrsmpostestimation.pdf

test_that("IRT manual 016 irt rsm postestimation: predict options after RSM", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "irt rsm ta1-ta5",
      "predict theta_eap, latent se(se_eap)",
      "predict p_ta1_0, pr outcome(ta1 0)",
      "predict p_ta1_1, pr outcome(ta1 1)",
      "predict p_ta1_2, pr outcome(ta1 2)",
      "predict p_ta1_3, pr outcome(ta1 3)",
      "predict p_ta1_marg0, pr marginal outcome(ta1 0)",
      "predict xb_ta1_2_fix, xb conditional(fixedonly) outcome(ta1 2)",
      "predict sc*, scores",
      "gen double psum = p_ta1_0 + p_ta1_1 + p_ta1_2 + p_ta1_3",
      "quietly summarize psum",
      'display "PSUM_MIN=" %16.12g r(min)',
      'display "PSUM_MAX=" %16.12g r(max)',
      "quietly summarize xb_ta1_2_fix",
      'display "XB_FIX=" %16.12g r(mean)',
      'display "XB_FIX_SD=" %16.12g r(sd)',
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
  # RSM fixedonly xb for k=2 is 2*beta_i + delta_2 = -a * (b_{1v0} + b_{2v1})
  expect_manual_num_approx(res, "XB_FIX", -0.8826766 * (-0.9930361 + 1.054185), tol = 3e-3)
  expect_manual_num_approx(res, "XB_FIX_SD", 0.0, tol = 1e-10)
  # Exact RSM marginal P(ta1 = 0) verified independently with mirt (0.2596661);
  # RSM constrains equal threshold spacings across items so it differs from empirical 0.2294.
  expect_manual_num_approx(res, "MARG0", 0.2596661, tol = 2e-3)
})
