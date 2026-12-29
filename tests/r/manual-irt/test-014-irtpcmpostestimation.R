# Stata 19 Item Response Theory Reference Manual — irt pcm postestimation
# https://www.stata.com/manuals/irtirtpcmpostestimation.pdf

test_that("IRT manual 014 irt pcm postestimation: predict options after PCM and GPCM", {
  res <- run_manual_example(
    c(
      'use "alike.dta", clear',
      "irt pcm v1-v8",
      "predict theta_eap, latent se(se_eap)",
      "predict p_v4_0, pr outcome(v4 0)",
      "predict p_v4_1, pr outcome(v4 1)",
      "predict p_v4_2, pr outcome(v4 2)",
      "predict xb_v4_1_fix, xb conditional(fixedonly) outcome(v4 1)",
      "predict p_v4_marg1, pr marginal outcome(v4 1)",
      "gen double psum = p_v4_0 + p_v4_1 + p_v4_2",
      "quietly summarize psum",
      'display "PSUM_MIN=" %16.12g r(min)',
      'display "PSUM_MAX=" %16.12g r(max)',
      "quietly summarize xb_v4_1_fix",
      'display "XB41_FIX=" %16.12g r(mean)',
      "gen double v4_is1 = (v4 == 1) if !missing(v4)",
      "quietly summarize v4_is1",
      'display "EMP1=" %16.12g r(mean)',
      "quietly summarize p_v4_marg1",
      'display "MARG1=" %16.12g r(mean)',
      "irt gpcm v1-v8",
      "predict theta_gpcm, latent ebmodes"
    ),
    data = "alike"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-6)
  # PCM fixedonly xb for k=1 is beta_{v4,1} = -a * b_{v4,1} = 0.8375472 * 0.3337874
  expect_manual_num_approx(res, "XB41_FIX", 0.8375472 * 0.3337874, tol = 2e-3)
  expect_manual_num_approx(res, "MARG1", manual_num(res, "EMP1"), tol = 0.02)
})
