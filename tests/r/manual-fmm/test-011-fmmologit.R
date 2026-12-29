# Stata 19 Finite Mixture Models Reference Manual — fmm: ologit
# https://www.stata.com/manuals/fmmfmmologit.pdf
#
# 2-component ordered logistic regression mixture with cutpoints, offset(),
# lcinvariant(cons), e(k_cat1), e(cat1), estat eform (OR), estat lcmean,
# and predict outcome().

test_that("FMM manual 011 fmm: ologit matches verified R MLE oracle", {
  set.seed(1911)
  n <- 500L
  x <- rnorm(n)
  off <- rnorm(n, 0, 0.15)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  eta <- ifelse(cls == 1L, 1.1 * x + off, -1.0 * x + off)
  ystar <- eta + rlogis(n)
  y <- ifelse(ystar < -0.8, 1L, ifelse(ystar < 0.8, 2L, 3L))
  df <- data.frame(y = y, x = x, off = off)
  X <- matrix(x, ncol = 1)
  cats <- c(1, 2, 3)

  o <- fmm_r_mle(
    list(list(family = "ologit", y = y, X = X, offset = off, cats = cats),
         list(family = "ologit", y = y, X = X, offset = off, cats = cats)),
    starts = list(c(0.2, 1.1, -0.8, log(1.6), -1.0, -0.8, log(1.6)))
  )

  res <- run_manual_example(
    c(
      'use "olog.dta", clear',
      'display "FIT_BEGIN"',
      "fmm 2, nolog: ologit y x, offset(off)",
      'display "FIT_END"',
      'display "KCAT=" %16.12g e(k_cat1)',
      'display "CAT3=" %16.12g el(e(cat1),1,3)',
      'display "EF_BEGIN"',
      "estat eform",
      'display "EF_END"',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"',
      "predict p_c1_o2, mu outcome(y 2) class(1)",
      "summarize p_c1_o2",
      'display "PM=" %16.12g r(mean)',
      "fmm 2, lcinvariant(cons) nolog: ologit y x",
      'display "INV_LL=" %16.12g e(ll)'
    ),
    dta_files = list("olog.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  fmm_expect_ll_match(fit, o$ll, tol = 5e-2, label = "ologit ll")
  expect_equal(manual_num(res, "KCAT"), 3)
  expect_equal(manual_num(res, "CAT3"), 3)
  ef <- manual_section(res, "EF_BEGIN", "EF_END")
  expect_manual_output_match(ef, "Odds ratio")
  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_manual_output_match(lcm, "Latent class marginal means")
  expect_true(is.finite(manual_num(res, "PM")))
  expect_true(is.finite(manual_num(res, "INV_LL")))
})
