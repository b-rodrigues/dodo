# Stata 19 Item Response Theory Reference Manual — irt 1pl postestimation
# https://www.stata.com/manuals/irtirt1plpostestimation.pdf
#
# Verifies predict (pr, xb, latent ebmeans/ebmodes + se(), conditional(fixedonly),
# marginal, outcome(), scores, intpoints()) and standard estat commands after irt 1pl.

test_that("IRT manual 004 irt 1pl postestimation: predict and estat options", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 1pl q1-q9",
      "predict theta_eap, latent se(se_eap)",
      "predict theta_map, latent ebmodes se(se_map)",
      "predict p_all*",
      "predict p_q1_marg, pr marginal outcome(q1)",
      "predict p_q1_fix, pr conditional(fixedonly) outcome(q1)",
      "predict xb_q1, xb outcome(q1)",
      "predict xb_q1_fix, xb conditional(fixedonly) outcome(q1)",
      "predict xb_q1_map, xb conditional(ebmodes) outcome(q1)",
      "predict sc*, scores",
      "quietly summarize theta_eap",
      'display "EAP_MEAN=" %16.12g r(mean)',
      'display "EAP_SD=" %16.12g r(sd)',
      "quietly summarize theta_map",
      'display "MAP_MEAN=" %16.12g r(mean)',
      "quietly summarize se_eap",
      'display "SE_EAP_MIN=" %16.12g r(min)',
      'display "SE_EAP_MAX=" %16.12g r(max)',
      "quietly summarize se_map",
      'display "SE_MAP_MIN=" %16.12g r(min)',
      "quietly summarize p_q1_marg",
      'display "P1_MARG=" %16.12g r(mean)',
      "quietly summarize p_q1_fix",
      'display "P1_FIX_SD=" %16.12g r(sd)',
      'display "P1_FIX_VAL=" %16.12g r(mean)',
      "quietly summarize xb_q1_fix",
      'display "XB1_FIX=" %16.12g r(mean)',
      "quietly summarize q1",
      'display "Q1_EMP=" %16.12g r(mean)',
      "gen double check_diff = abs(p_all1 - invlogit(xb_q1))",
      "quietly summarize check_diff",
      'display "MAX_LINK_ERR=" %16.12g r(max)',
      "estat ic",
      'display "AIC=" %16.12g r(S)[1,5]',
      'display "BIC=" %16.12g r(S)[1,6]',
      "estat vce",
      "estat summarize"
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option ebmeans assumed")
  expect_manual_output_match(res, "using 7 quadrature points")
  expect_manual_num_approx(res, "EAP_MEAN", 0.0, tol = 0.05)
  expect_true(manual_num(res, "EAP_SD") > 0.5 && manual_num(res, "EAP_SD") < 1.0)
  expect_manual_num_approx(res, "MAP_MEAN", 0.0, tol = 0.08)
  expect_true(manual_num(res, "SE_EAP_MIN") > 0 && manual_num(res, "SE_EAP_MAX") < 1.1)
  expect_true(manual_num(res, "SE_MAP_MIN") > 0)
  # Fixed-only xb is constant = beta_1 = -a * b_1 = 0.852123 * 0.7071339 = 0.602565
  expect_manual_num_approx(res, "XB1_FIX", 0.852123 * 0.7071339, tol = 2e-3)
  expect_manual_num_approx(res, "P1_FIX_SD", 0.0, tol = 1e-10)
  expect_manual_num_approx(res, "P1_FIX_VAL", plogis(0.852123 * 0.7071339), tol = 1e-3)
  # Marginal mean matches empirical mean closely
  expect_manual_num_approx(res, "P1_MARG", manual_num(res, "Q1_EMP"), tol = 0.01)
  # Conditional probability matches invlogit(xb)
  expect_manual_num_approx(res, "MAX_LINK_ERR", 0.0, tol = 1e-6)
  # AIC = -2*ll + 2*k = 8284.7032 + 20 = 8304.7032
  expect_manual_num_approx(res, "AIC", 8304.7032, tol = 0.05)
  expect_manual_num_approx(res, "BIC", 8304.7032 + 10 * (log(800) - 2), tol = 0.05)
})
