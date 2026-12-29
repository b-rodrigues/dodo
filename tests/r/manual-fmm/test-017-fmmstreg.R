# Stata 19 Finite Mixture Models Reference Manual — fmm: streg
# https://www.stata.com/manuals/fmmfmmstreg.pdf
#
# Tests all 5 survival distributions (exponential, weibull, 2-param gamma,
# loglogistic/llogistic, lognormal/lnormal), PH vs time (AFT), offset(),
# predict survival, estat eform (Haz. ratio vs Time ratio), and error cases.

test_that("FMM manual 017 fmm: streg supports all 5 distributions matching R MLE oracle", {
  set.seed(1917)
  n <- 350L
  x <- rnorm(n)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  t_true <- ifelse(cls == 1L, rweibull(n, shape = 1.6, scale = exp(0.2 + 0.3 * x)),
                   rweibull(n, shape = 2.0, scale = exp(1.6 - 0.2 * x)))
  cens <- runif(n, 2.0, 12.0)
  t_obs <- pmin(t_true, cens)
  fail <- as.numeric(t_true <= cens)
  off <- rnorm(n, 0, 0.1)
  df <- data.frame(t = t_obs, fail = fail, x = x, off = off)
  X <- model.matrix(~ x, data = df)

  o_exp_ph <- fmm_r_mle(
    list(list(family = "exponential", y = t_obs, d = fail, X = X, aft = FALSE),
         list(family = "exponential", y = t_obs, d = fail, X = X, aft = FALSE)),
    starts = list(c(0.2, -0.2, -0.3, -1.6, 0.2))
  )
  o_exp_aft <- fmm_r_mle(
    list(list(family = "exponential", y = t_obs, d = fail, X = X, aft = TRUE),
         list(family = "exponential", y = t_obs, d = fail, X = X, aft = TRUE)),
    starts = list(c(0.2, 0.2, 0.3, 1.6, -0.2))
  )
  o_weib_ph <- fmm_r_mle(
    list(list(family = "weibull", y = t_obs, d = fail, X = X, aft = FALSE),
         list(family = "weibull", y = t_obs, d = fail, X = X, aft = FALSE)),
    starts = list(c(0.2, -0.3, -0.5, log(1.6), -3.2, 0.4, log(2.0)))
  )
  o_weib_aft <- fmm_r_mle(
    list(list(family = "weibull", y = t_obs, d = fail, X = X, aft = TRUE),
         list(family = "weibull", y = t_obs, d = fail, X = X, aft = TRUE)),
    starts = list(c(0.2, 0.2, 0.3, log(1.6), 1.6, -0.2, log(2.0)))
  )
  o_gam <- fmm_r_mle(
    list(list(family = "gamma", y = t_obs, d = fail, X = X),
         list(family = "gamma", y = t_obs, d = fail, X = X)),
    starts = list(c(0.2, 0.2, 0.3, log(0.6), 1.5, -0.2, log(0.5)))
  )
  o_llog <- fmm_r_mle(
    list(list(family = "loglogistic", y = t_obs, d = fail, X = X),
         list(family = "loglogistic", y = t_obs, d = fail, X = X)),
    starts = list(c(0.2, 0.1, 0.3, log(0.4), 1.4, -0.2, log(0.35)))
  )
  o_lnorm <- fmm_r_mle(
    list(list(family = "lognormal", y = t_obs, d = fail, X = X),
         list(family = "lognormal", y = t_obs, d = fail, X = X)),
    starts = list(c(0.2, 0.1, 0.3, log(0.6), 1.4, -0.2, log(0.5)))
  )

  res <- run_manual_example(
    c(
      'use "st.dta", clear',
      "capture noisily fmm 2: streg x, dist(weibull)",
      'display "ERR_NOST=" _rc',
      "stset t, failure(fail)",
      "capture noisily fmm 2: streg x",
      'display "ERR_NODIST=" _rc',
      "fmm 2, nolog: streg x, distribution(exponential)",
      'display "LL_EXP_PH=" %16.12g e(ll)',
      'display "EF_EXP_PH_BEGIN"',
      "estat eform",
      'display "EF_EXP_PH_END"',
      "fmm 2, nolog: streg x, distribution(exponential) time",
      'display "LL_EXP_AFT=" %16.12g e(ll)',
      'display "EF_EXP_AFT_BEGIN"',
      "estat eform",
      'display "EF_EXP_AFT_END"',
      "fmm 2, nolog: streg x, distribution(weibull)",
      'display "LL_WEIB_PH=" %16.12g e(ll)',
      'display "EF_WEIB_PH_BEGIN"',
      "estat eform",
      'display "EF_WEIB_PH_END"',
      "fmm 2, nolog: streg x, distribution(weibull) time",
      'display "LL_WEIB_AFT=" %16.12g e(ll)',
      'display "EF_WEIB_AFT_BEGIN"',
      "estat eform",
      'display "EF_WEIB_AFT_END"',
      "fmm 2, nolog: streg x, distribution(gamma)",
      'display "LL_GAM=" %16.12g e(ll)',
      "fmm 2, nolog: streg x, distribution(llogistic)",
      'display "LL_LLOG=" %16.12g e(ll)',
      "fmm 2, nolog: streg x, distribution(lnormal)",
      'display "LL_LNORM=" %16.12g e(ll)',
      "predict sv*, survival",
      "summarize sv1",
      'display "SV_MIN=" %16.12g r(min)',
      'display "SV_MAX=" %16.12g r(max)',
      "fmm 2, nolog: streg x, distribution(weibull) offset(off)",
      'display "LL_OFF=" %16.12g e(ll)'
    ),
    dta_files = list("st.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ERR_NOST"), 119)
  expect_equal(manual_num(res, "ERR_NODIST"), 198)
  expect_manual_num_approx(res, "LL_EXP_PH", o_exp_ph$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_EXP_AFT", o_exp_aft$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_WEIB_PH", o_weib_ph$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_WEIB_AFT", o_weib_aft$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_GAM", o_gam$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_LLOG", o_llog$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL_LNORM", o_lnorm$ll, tol = 5e-2)
  expect_true(is.finite(manual_num(res, "LL_OFF")))

  expect_manual_output_match(manual_section(res, "EF_EXP_PH_BEGIN", "EF_EXP_PH_END"), "Haz\\. ratio")
  expect_manual_output_match(manual_section(res, "EF_EXP_AFT_BEGIN", "EF_EXP_AFT_END"), "Time ratio")
  expect_manual_output_match(manual_section(res, "EF_WEIB_PH_BEGIN", "EF_WEIB_PH_END"), "Haz\\. ratio")
  expect_manual_output_match(manual_section(res, "EF_WEIB_AFT_BEGIN", "EF_WEIB_AFT_END"), "Time ratio")

  expect_true(manual_num(res, "SV_MIN") >= 0 && manual_num(res, "SV_MAX") <= 1)
})
