# Stata 19 Item Response Theory Reference Manual — irt 2pl postestimation
# https://www.stata.com/manuals/irtirt2plpostestimation.pdf

test_that("IRT manual 006 irt 2pl postestimation: predict and estat options", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      "predict theta_eap, latent se(se_eap)",
      "predict theta_map, latent ebmodes se(se_map)",
      "predict p_all*",
      "predict p1_marg, pr marginal outcome(q1)",
      "predict xb1_fix, xb conditional(fixedonly) outcome(q1)",
      "predict xb1_eap, xb outcome(q1)",
      "predict sc*, scores",
      "quietly summarize theta_eap",
      'display "EAP_MEAN=" %16.12g r(mean)',
      'display "EAP_SD=" %16.12g r(sd)',
      "quietly summarize xb1_fix",
      'display "XB1_FIX=" %16.12g r(mean)',
      "gen double err = abs(p_all1 - invlogit(xb1_eap))",
      "quietly summarize err",
      'display "MAX_ERR=" %16.12g r(max)',
      "quietly summarize sc1",
      'display "SC1_SUM=" %16.12g r(sum)',
      "quietly summarize p1_marg",
      'display "P1_MARG=" %16.12g r(mean)',
      "quietly summarize q1",
      'display "Q1_EMP=" %16.12g r(mean)',
      "estat ic",
      'display "AIC=" %16.12g r(S)[1,5]',
      "estat vce"
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EAP_MEAN", 0.0, tol = 0.05)
  expect_true(manual_num(res, "EAP_SD") > 0.5 && manual_num(res, "EAP_SD") < 1.0)
  expect_manual_num_approx(res, "XB1_FIX", 1.615292 * 0.4745635, tol = 3e-3)
  expect_manual_num_approx(res, "MAX_ERR", 0.0, tol = 1e-6)
  # Score sums are zero at MLE!
  expect_manual_num_approx(res, "SC1_SUM", 0.0, tol = 1e-2)
  expect_manual_num_approx(res, "P1_MARG", manual_num(res, "Q1_EMP"), tol = 0.01)
  expect_manual_num_approx(res, "AIC", -2 * (-4118.4697) + 2 * 18, tol = 0.05)
})
