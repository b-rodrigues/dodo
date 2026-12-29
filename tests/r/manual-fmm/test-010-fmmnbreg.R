# Stata 19 Finite Mixture Models Reference Manual — fmm: nbreg
# https://www.stata.com/manuals/fmmfmmnbreg.pdf
#
# 2-component negative binomial mixtures with dispersion(mean) and
# dispersion(constant), exposure(), offset(), and estat eform (IRR).

test_that("FMM manual 010 fmm: nbreg matches verified R MLE oracle", {
  set.seed(1910)
  n <- 400L
  x <- rnorm(n)
  exp_v <- runif(n, 0.5, 2.5)
  off <- log(exp_v)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  mu1 <- exp(0.3 + 0.4 * x + off)
  mu2 <- exp(2.1 - 0.3 * x + off)
  y <- ifelse(cls == 1L, rnbinom(n, size = 2.0, mu = mu1), rnbinom(n, size = 3.0, mu = mu2))
  df <- data.frame(y = y, x = x, exp_v = exp_v, off = off)
  X <- model.matrix(~ x, data = df)

  o_mean <- fmm_r_mle(
    list(list(family = "nbinomial", disp = "mean", y = y, X = X, offset = off),
         list(family = "nbinomial", disp = "mean", y = y, X = X, offset = off)),
    starts = list(c(0.2, 0.3, 0.4, log(0.5), 2.1, -0.3, log(0.33)))
  )
  o_const <- fmm_r_mle(
    list(list(family = "nbinomial", disp = "constant", y = y, X = X, offset = off),
         list(family = "nbinomial", disp = "constant", y = y, X = X, offset = off)),
    starts = list(c(0.2, 0.3, 0.4, log(0.8), 2.1, -0.3, log(2.5)))
  )

  res <- run_manual_example(
    c(
      'use "nb.dta", clear',
      'display "MEAN_BEGIN"',
      "fmm 2, nolog: nbreg y x, exposure(exp_v)",
      'display "MEAN_END"',
      'display "EF_BEGIN"',
      "estat eform",
      'display "EF_END"',
      'display "CONST_BEGIN"',
      "fmm 2, nolog: nbreg y x, dispersion(constant) offset(off)",
      'display "CONST_END"'
    ),
    dta_files = list("nb.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  mm <- manual_section(res, "MEAN_BEGIN", "MEAN_END")
  fmm_expect_ll_match(mm, o_mean$ll, tol = 5e-2, label = "nbreg mean ll")
  expect_manual_any_class_coef(mm, "^\\s*x\\s+", c(o_mean$par[3], o_mean$par[6]), tol = 5e-2, label = "nbreg mean x")

  ef <- manual_section(res, "EF_BEGIN", "EF_END")
  expect_manual_output_match(ef, "IRR")

  mc <- manual_section(res, "CONST_BEGIN", "CONST_END")
  fmm_expect_ll_match(mc, o_const$ll, tol = 5e-2, label = "nbreg constant ll")
})
