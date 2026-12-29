# Stata 19 Item Response Theory Reference Manual — irt 3pl postestimation
# https://www.stata.com/manuals/irtirt3plpostestimation.pdf

test_that("IRT manual 008 irt 3pl postestimation: predict options honor guessing parameter", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 3pl q1-q9",
      "predict theta_eap, latent se(se_eap)",
      "predict p_all*",
      "predict xb7, xb outcome(q7)",
      "predict p7_fix, pr conditional(fixedonly) outcome(q7)",
      "predict p7_marg, pr marginal outcome(q7)",
      "predict sc*, scores",
      "scalar c_hat = invlogit(_b[/:c])",
      "gen double err = abs(p_all7 - (invlogit(_b[/:c]) + (1 - invlogit(_b[/:c]))*invlogit(xb7)))",
      "quietly summarize err",
      'display "MAX_3PL_ERR=" %16.12g r(max)',
      "quietly summarize p7_fix",
      'display "P7_FIX=" %16.12g r(mean)',
      "quietly summarize p7_marg",
      'display "P7_MARG=" %16.12g r(mean)',
      "quietly summarize q7",
      'display "Q7_EMP=" %16.12g r(mean)',
      "quietly summarize sc1",
      'display "SC1_SUM=" %16.12g r(sum)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "MAX_3PL_ERR", 0.0, tol = 1e-6)
  expect_true(manual_num(res, "P7_FIX") > 0.09)
  expect_manual_num_approx(res, "P7_MARG", manual_num(res, "Q7_EMP"), tol = 0.01)
  expect_manual_num_approx(res, "SC1_SUM", 0.0, tol = 0.05)
})
