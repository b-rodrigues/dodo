# Stata 19 Finite Mixture Models Reference Manual — fmm: oprobit
# https://www.stata.com/manuals/fmmfmmoprobit.pdf
#
# 2-component ordered probit regression mixture with cutpoints, offset(),
# e(k_cat1), e(cat1), estat lcmean, and predict outcome().

test_that("FMM manual 012 fmm: oprobit matches verified R MLE oracle", {
  set.seed(1912)
  n <- 500L
  x <- rnorm(n)
  off <- rnorm(n, 0, 0.15)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  eta <- ifelse(cls == 1L, 1.0 * x + off, -0.9 * x + off)
  ystar <- eta + rnorm(n)
  y <- ifelse(ystar < -0.5, 1L, ifelse(ystar < 0.5, 2L, 3L))
  df <- data.frame(y = y, x = x, off = off)
  X <- matrix(x, ncol = 1)
  cats <- c(1, 2, 3)

  o <- fmm_r_mle(
    list(list(family = "oprobit", y = y, X = X, offset = off, cats = cats),
         list(family = "oprobit", y = y, X = X, offset = off, cats = cats)),
    starts = list(c(0.2, 1.0, -0.5, log(1.0), -0.9, -0.5, log(1.0)))
  )

  res <- run_manual_example(
    c(
      'use "oprob.dta", clear',
      'display "FIT_BEGIN"',
      "fmm 2, nolog: oprobit y x, offset(off)",
      'display "FIT_END"',
      'display "KCAT=" %16.12g e(k_cat1)',
      'display "CAT1=" %16.12g el(e(cat1),1,1)',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"',
      "predict p_c2_o3, mu outcome(y 3) class(2)",
      "summarize p_c2_o3",
      'display "PM=" %16.12g r(mean)'
    ),
    dta_files = list("oprob.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  fmm_expect_ll_match(fit, o$ll, tol = 5e-2, label = "oprobit ll")
  expect_equal(manual_num(res, "KCAT"), 3)
  expect_equal(manual_num(res, "CAT1"), 1)
  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_manual_output_match(lcm, "Latent class marginal means")
  pm <- manual_num(res, "PM")
  expect_true(is.finite(pm) && pm >= 0 && pm <= 1)
})
