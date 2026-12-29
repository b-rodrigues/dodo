# Stata 19 Item Response Theory Reference Manual — irt hybrid postestimation
# https://www.stata.com/manuals/irtirthybridpostestimation.pdf

test_that("IRT manual 018 irt hybrid postestimation: lrtest and predict", {
  res <- run_manual_example(
    c(
      'use "science.dta", clear',
      "irt nrm q1-q4",
      "estimates store full_nrm",
      "irt hybrid (nrm q1-q3) (pcm q4)",
      "lrtest . full_nrm",
      'display "LR_CHI2=" %16.12g r(chi2)',
      'display "LR_DF=" %16.12g r(df)',
      "predict theta_eap, latent se(se_eap)",
      "predict theta_map, latent ebmodes se(se_map)",
      "predict p_q1_2, pr outcome(q1 2)",
      "predict p_q4_3, pr outcome(q4 3)",
      "predict sc*, scores",
      "quietly summarize theta_eap",
      'display "EAP_MEAN=" %16.12g r(mean)',
      "quietly summarize p_q4_3",
      'display "PQ4_3=" %16.12g r(mean)'
    ),
    data = "science"
  )

  expect_identical(res$status, 0L, info = res$output)
  # 2 * (-9152.244 - (-9168.2854)) = 32.0828 on df = 2
  expect_manual_num_approx(res, "LR_CHI2", 2 * (-9152.244 - (-9168.2854)), tol = 0.05)
  expect_manual_num_approx(res, "LR_DF", 2, tol = 0)
  expect_manual_num_approx(res, "EAP_MEAN", 0.0, tol = 0.05)
  expect_true(manual_num(res, "PQ4_3") > 0 && manual_num(res, "PQ4_3") < 1)
})
