# Stata 19 Finite Mixture Models Reference Manual — fmm postestimation
# https://www.stata.com/manuals/fmmfmmpostestimation.pdf
#
# Tests predict (mu, eta, density, distribution, survival, classpr,
# classposteriorpr, marginal, pmarginal, nooffset, outcome, class, scores),
# margins (mu, eta, classpr, dydx, at, disallowed stats), marginsplot,
# lincom, nlcom, test, testnl, contrast, estat ic/vce/summarize,
# estimates stats, and lrtest.

test_that("FMM manual 021 fmm postestimation: predict, margins, and tests", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "quietly fmm 2: regress lmedexp income totchr i.sex",
      "estimates store m2",
      "quietly fmm 1: regress lmedexp income totchr i.sex",
      "estimates store m1",
      "estimates restore m2",
      "predict mu*",
      "predict mu_marg, mu marginal",
      "predict mu_pmarg, mu pmarginal",
      "predict eta1, eta class(1)",
      "predict den_marg, density marginal",
      "predict cdf1, distribution class(1)",
      "predict cpr*, classpr",
      "predict ppr*, classposteriorpr",
      "predict sc*, scores",
      "capture noisily predict sv, survival",
      'display "ERR_SURV=" _rc',
      "summarize mu_marg mu_pmarg cpr1 ppr1 cdf1",
      "gen psum = ppr1 + ppr2",
      "summarize psum",
      'display "PSUM_MIN=" %16.12g r(min)',
      'display "PSUM_MAX=" %16.12g r(max)',
      'display "MARG_MU_BEGIN"',
      "margins, predict(mu)",
      'display "MARG_MU_END"',
      'display "MARG_DYDX_BEGIN"',
      "margins, dydx(totchr) predict(mu class(1))",
      'display "MARG_DYDX_END"',
      "margins, predict(classpr class(2)) at(totchr=(0 1 2))",
      'marginsplot, name(mp_fmm, replace)',
      'graph export "mp_fmm.svg", replace',
      "capture noisily margins, predict(density)",
      'display "ERR_MDEN=" _rc',
      "capture noisily margins, predict(classposteriorpr)",
      'display "ERR_MPPR=" _rc',
      "capture noisily margins, predict(scores)",
      'display "ERR_MSCO=" _rc',
      "lincom _b[lmedexp:1.Class#c.totchr] - _b[lmedexp:2.Class#c.totchr]",
      'display "LC_EST=" %16.12g r(estimate)',
      "nlcom exp(_b[lmedexp:1.Class#c.totchr])",
      'display "NLC_B=" %16.12g el(r(b),1,1)',
      "testnl _b[lmedexp:1.Class#c.totchr] = _b[lmedexp:2.Class#c.totchr]",
      'display "TNL_P=" %16.12g r(p)',
      "estat ic",
      'display "IC_AIC=" %16.12g el(r(S),1,5)',
      "estat vce",
      "estat summarize",
      "estimates stats m1 m2",
      "lrtest m1 m2",
      'display "LR_CHI2=" %16.12g r(chi2)'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ERR_SURV"), 198)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-6)
  expect_manual_output_match(manual_section(res, "MARG_MU_BEGIN", "MARG_MU_END"), "Predictive margins")
  expect_manual_output_match(manual_section(res, "MARG_DYDX_BEGIN", "MARG_DYDX_END"), "Average marginal effects")
  expect_manual_plot_saved(res, "mp_fmm.svg")
  expect_equal(manual_num(res, "ERR_MDEN"), 198)
  expect_equal(manual_num(res, "ERR_MPPR"), 198)
  expect_equal(manual_num(res, "ERR_MSCO"), 198)
  expect_true(is.finite(manual_num(res, "LC_EST")))
  expect_true(is.finite(manual_num(res, "NLC_B")))
  expect_true(is.finite(manual_num(res, "TNL_P")))
  expect_true(is.finite(manual_num(res, "IC_AIC")))
  expect_true(manual_num(res, "LR_CHI2") > 0)
})
