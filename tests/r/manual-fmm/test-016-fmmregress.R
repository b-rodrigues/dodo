# Stata 19 Finite Mixture Models Reference Manual — fmm: regress
# https://www.stata.com/manuals/fmmfmmregress.pdf
#
# Quick starts:
#   fmm 2: regress y
#   fmm 7, lcinvariant(errvar): regress y
#   fmm 2: regress y x1 x2
#   fmm 2, lcprob(z1 z2): regress y x1 x2
#   fmm 2, vce(robust): regress y x1 x2
#   fmm 2, lcinvariant(coef): regress y x1 x2

test_that("FMM manual 016 fmm: regress quick starts match verified R MLE oracle", {
  set.seed(1916)
  n <- 350L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(0.1 + 0.7 * z1 - 0.5 * z2), 2L, 1L)
  y <- ifelse(cls == 1L, 1.0 + 0.8 * x1 - 0.4 * x2 + rnorm(n, 0, 0.7),
              5.5 - 0.6 * x1 + 1.1 * x2 + rnorm(n, 0, 0.9))
  df <- data.frame(y = y, x1 = x1, x2 = x2, z1 = z1, z2 = z2)
  X0 <- matrix(1, n, 1)
  X <- model.matrix(~ x1 + x2, data = df)
  Z <- model.matrix(~ z1 + z2, data = df)

  o_int <- fmm_r_mle(
    list(list(family = "gaussian", y = y, X = X0),
         list(family = "gaussian", y = y, X = X0)),
    starts = list(c(0.1, 1.0, log(1.0), 5.5, log(1.2)))
  )
  o_reg <- fmm_r_mle(
    list(list(family = "gaussian", y = y, X = X),
         list(family = "gaussian", y = y, X = X)),
    starts = list(c(0.1, 1.0, 0.8, -0.4, log(0.7), 5.5, -0.6, 1.1, log(0.9)))
  )
  o_lcp <- fmm_r_mle(
    list(list(family = "gaussian", y = y, X = X),
         list(family = "gaussian", y = y, X = X)),
    Z = Z,
    starts = list(c(0.1, 0.7, -0.5, 1.0, 0.8, -0.4, log(0.7), 5.5, -0.6, 1.1, log(0.9)))
  )

  res <- run_manual_example(
    c(
      'use "reg.dta", clear',
      "fmm 2, nolog: regress y",
      'display "INT_LL=" %16.12g e(ll)',
      "fmm 7, lcinvariant(errvar) nolog: regress y",
      'display "F7_K=" %16.12g e(k)',
      'display "F7_RANK=" %16.12g e(rank)',
      'display "F7_LK=" %16.12g el(e(lclass_k_levels),1,1)',
      'display "F7_LL=" %16.12g e(ll)',
      'display "REG_BEGIN"',
      "fmm 2, nolog: regress y x1 x2",
      'display "REG_END"',
      'display "REG_LL=" %16.12g e(ll)',
      "fmm 2, lcprob(z1 z2) nolog: regress y x1 x2",
      'display "LCP_LL=" %16.12g e(ll)',
      "fmm 2, vce(robust) nolog: regress y x1 x2",
      'display "ROB_VCE=" e(vce)',
      "fmm 2, lcinvariant(coef) nolog: regress y x1 x2",
      'display "INV_LL=" %16.12g e(ll)'
    ),
    dta_files = list("reg.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "INT_LL", o_int$ll, tol = 1e-2)
  expect_equal(manual_num(res, "F7_LK"), 7)
  expect_equal(manual_num(res, "F7_K"), 20)    # 6 class logits + 7 means + 7 constrained errvar cols
  expect_true(manual_num(res, "F7_RANK") <= 14 && manual_num(res, "F7_RANK") >= 10) # 6 class logits + 7 means + 1 shared errvar (minus any merged duplicate class)
  expect_true(is.finite(manual_num(res, "F7_LL")))
  expect_manual_num_approx(res, "REG_LL", o_reg$ll, tol = 1e-2)
  rm <- manual_section(res, "REG_BEGIN", "REG_END")
  expect_manual_any_class_coef(rm, "^\\s*x1\\s+", c(o_reg$par[3], o_reg$par[7]), tol = 1e-2, label = "regress x1")
  expect_manual_num_approx(res, "LCP_LL", o_lcp$ll, tol = 1e-2)
  expect_identical(manual_tag(res, "ROB_VCE"), "robust")
  expect_true(manual_num(res, "INV_LL") <= o_reg$ll + 1e-2)
})
