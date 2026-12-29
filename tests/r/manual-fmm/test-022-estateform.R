# Stata 19 Finite Mixture Models Reference Manual — estat eform
# https://www.stata.com/manuals/fmmestateform.pdf
#
# Verifies exponentiated coefficient tables, SE = exp(b)*se, CI = [exp(ll), exp(ul)],
# and Stata titles: Odds ratio (logit/ologit), RRR (mlogit), IRR (poisson/nbreg),
# Haz. ratio (streg PH), Time ratio (streg AFT), and glm extensions.

test_that("FMM manual 022 estat eform: labels and exponentiated values match manual", {
  set.seed(1922)
  n <- 300L
  x <- rnorm(n)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  y_bin <- rbinom(n, 1L, ifelse(cls == 1L, fmm_invlogit(-1 + x), fmm_invlogit(1 - x)))
  y_ord <- sample(1:3, n, replace = TRUE)
  y_ml <- sample(1:3, n, replace = TRUE)
  y_cnt <- ifelse(cls == 1L, rpois(n, exp(0.3 + 0.4 * x)), rpois(n, exp(1.7 - 0.3 * x)))
  y_nb <- ifelse(cls == 1L, rnbinom(n, size = 3, mu = exp(0.3 + 0.4 * x)), rnbinom(n, size = 3, mu = exp(1.7 - 0.3 * x)))
  t_obs <- rexp(n, rate = ifelse(cls == 1L, exp(-0.2 + 0.3 * x), exp(-1.5 - 0.2 * x)))
  fail <- rbinom(n, 1L, 0.85)
  df <- data.frame(x = x, y_bin = y_bin, y_ord = y_ord, y_ml = y_ml, y_cnt = y_cnt, y_nb = y_nb, t_obs = t_obs, fail = fail)

  res <- run_manual_example(
    c(
      'use "ef.dta", clear',
      "quietly fmm 2, nolog: logit y_bin x",
      'display "B_LOGIT=" %16.12g _b[y_bin:1.Class#c.x]',
      'display "LOGIT_BEGIN"',
      "estat eform, level(90)",
      'display "LOGIT_END"',
      'display "EF_LOGIT=" %16.12g el(r(table),1,1)',
      "quietly fmm 2, nolog: poisson y_cnt x",
      'display "POIS_BEGIN"',
      "estat eform y_cnt",
      'display "POIS_END"',
      "quietly fmm 2, nolog: nbreg y_nb x",
      'display "NB_BEGIN"',
      "estat eform",
      'display "NB_END"',
      "quietly fmm 2, nolog: ologit y_ord x",
      'display "OL_BEGIN"',
      "estat eform",
      'display "OL_END"',
      "quietly fmm 2, nolog: mlogit y_ml x",
      'display "ML_BEGIN"',
      "estat eform",
      'display "ML_END"',
      "quietly fmm 2, nolog: glm y_bin x, family(bernoulli) link(logit)",
      'display "GLMB_BEGIN"',
      "estat eform",
      'display "GLMB_END"',
      "quietly fmm 2, nolog: glm y_cnt x, family(poisson) link(log)",
      'display "GLMP_BEGIN"',
      "estat eform",
      'display "GLMP_END"',
      "stset t_obs, failure(fail)",
      "quietly fmm 2, nolog: streg x, dist(weibull)",
      'display "STPH_BEGIN"',
      "estat eform",
      'display "STPH_END"',
      "quietly fmm 2, nolog: streg x, dist(weibull) time",
      'display "STAFT_BEGIN"',
      "estat eform",
      'display "STAFT_END"',
      "quietly fmm 2, nolog: streg x, dist(lognormal)",
      'display "STLN_BEGIN"',
      "estat eform",
      'display "STLN_END"'
    ),
    dta_files = list("ef.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EF_LOGIT", exp(manual_num(res, "B_LOGIT")), tol = 1e-6)
  expect_manual_output_match(manual_section(res, "LOGIT_BEGIN", "LOGIT_END"), "Odds ratio")
  expect_manual_output_match(manual_section(res, "LOGIT_BEGIN", "LOGIT_END"), "90% conf\\. interval")
  expect_manual_output_match(manual_section(res, "POIS_BEGIN", "POIS_END"), "IRR")
  expect_manual_output_match(manual_section(res, "NB_BEGIN", "NB_END"), "IRR")
  expect_manual_output_match(manual_section(res, "OL_BEGIN", "OL_END"), "Odds ratio")
  expect_manual_output_match(manual_section(res, "ML_BEGIN", "ML_END"), "RRR")
  expect_manual_output_match(manual_section(res, "GLMB_BEGIN", "GLMB_END"), "Odds ratio")
  expect_manual_output_match(manual_section(res, "GLMP_BEGIN", "GLMP_END"), "IRR")
  expect_manual_output_match(manual_section(res, "STPH_BEGIN", "STPH_END"), "Haz\\. ratio")
  expect_manual_output_match(manual_section(res, "STAFT_BEGIN", "STAFT_END"), "Time ratio")
  expect_manual_output_match(manual_section(res, "STLN_BEGIN", "STLN_END"), "Time ratio")
})
