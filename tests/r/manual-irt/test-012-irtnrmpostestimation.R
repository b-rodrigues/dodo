# Stata 19 Item Response Theory Reference Manual — irt nrm postestimation
# https://www.stata.com/manuals/irtirtnrmpostestimation.pdf

test_that("IRT manual 012 irt nrm postestimation: predict options after NRM", {
  res <- run_manual_example(
    c(
      'use "science.dta", clear',
      "irt nrm q1-q4",
      "predict theta_eap, latent se(se_eap)",
      "predict theta_map, latent ebmodes",
      "predict p_q1_1, pr outcome(q1 1)",
      "predict p_q1_2, pr outcome(q1 2)",
      "predict p_q1_3, pr outcome(q1 3)",
      "predict p_q1_4, pr outcome(q1 #4)",
      "predict p_q1_marg1, pr marginal outcome(q1 1)",
      "predict xb_q1_2, xb outcome(q1 2)",
      "predict xb_q1_2_fix, xb conditional(fixedonly) outcome(q1 2)",
      "predict sc*, scores",
      "gen double psum = p_q1_1 + p_q1_2 + p_q1_3 + p_q1_4",
      "quietly summarize psum",
      'display "PSUM_MIN=" %16.12g r(min)',
      'display "PSUM_MAX=" %16.12g r(max)',
      "quietly summarize xb_q1_2_fix",
      'display "XB12_FIX=" %16.12g r(mean)',
      'display "XB12_FIX_SD=" %16.12g r(sd)',
      "gen double q1_is1 = (q1 == 1) if !missing(q1)",
      "quietly summarize q1_is1",
      'display "EMP1=" %16.12g r(mean)',
      "quietly summarize p_q1_marg1",
      'display "MARG1=" %16.12g r(mean)'
    ),
    data = "science"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-6)
  # NRM fixedonly xb = beta_{1,2} = -a_{1,2} * b_{1,2} = -0.4349366 * (-0.8531528)
  expect_manual_num_approx(res, "XB12_FIX", 0.4349366 * 0.8531528, tol = 3e-3)
  expect_manual_num_approx(res, "XB12_FIX_SD", 0.0, tol = 1e-10)
  expect_manual_num_approx(res, "MARG1", manual_num(res, "EMP1"), tol = 0.02)
})
