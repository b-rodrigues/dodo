# Stata 19 Item Response Theory Reference Manual — irt, group() postestimation
# https://www.stata.com/manuals/irtirtgrouppostestimation.pdf

test_that("IRT manual 020 irt, group() postestimation: latent predictions and greport post", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "irt 2pl q1-q5, group(female)",
      "predict theta_eap, latent se(se_eap)",
      "predict p_q1, pr outcome(q1)",
      "predict p_q1_marg, pr marginal outcome(q1)",
      "quietly summarize theta_eap if female == 0",
      'display "M_MEAN=" %16.12g r(mean)',
      "quietly summarize theta_eap if female == 1",
      'display "F_MEAN=" %16.12g r(mean)',
      "quietly summarize p_q1_marg if female == 1",
      'display "F_P1_MARG=" %16.12g r(mean)',
      "quietly summarize q1 if female == 1",
      'display "F_Q1_EMP=" %16.12g r(mean)',
      "estat greport, post",
      "matrix list e(b)"
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  # Males have prior mean 0, females around -0.135
  expect_manual_num_approx(res, "M_MEAN", 0.0, tol = 0.05)
  expect_manual_num_approx(res, "F_MEAN", -0.1348, tol = 0.06)
  expect_manual_num_approx(res, "F_P1_MARG", manual_num(res, "F_Q1_EMP"), tol = 0.03)
})
