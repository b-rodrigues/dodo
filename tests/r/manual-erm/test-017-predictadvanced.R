# Stata 19 Extended Regression Models Reference Manual — predict advanced
# https://www.stata.com/manuals/ermpredictadvanced.pdf

test_that("ERM manual 017 predictadvanced: equation(), fix(), base(), scores, and validation", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) select(graduate = hsgpa income i.roommate i.program)",
      "predict double hsgpa_hat, equation(hsgpa) mean",
      "predict double hsgpa_xb, equation(hsgpa) xb",
      "predict double hsgpa_ystar, equation(hsgpa) ystar(2, 4)",
      "predict double hsgpa_e, equation(hsgpa) e(2, 4)",
      "predict double hsgpa_pr, equation(hsgpa) pr(2, 4)",
      "predict double hsgpa_exp, equation(hsgpa) expmean",
      "predict double grad_pr, equation(graduate) pr",
      "predict double grad_mean, equation(graduate) mean",
      "predict double grad_xb, equation(graduate) xb",
      "predict double p_fix, fix(hsgpa)",
      "predict double p_noasf, fixedasf",
      "predict double p_base, base(hsgpa=3)",
      "predict double p_asf",
      "predict double sc*, scores",
      "generate double d_fix = abs(p_fix - p_noasf)",
      "summarize d_fix",
      'display "D_FIX_MAX=" %16.10g r(max)',
      "generate double d_base_noasf = abs(p_base - p_noasf)",
      "summarize d_base_noasf",
      'display "D_BASE_NOASF=" %16.10g r(max)',
      "summarize p_base",
      'display "P_BASE_MEAN=" %16.10g r(mean)',
      "summarize p_asf",
      'display "P_ASF_MEAN=" %16.10g r(mean)',
      "summarize hsgpa_hat",
      'display "HSGPA_HAT=" %16.10g r(mean)',
      "generate double d_grad = abs(grad_pr - grad_mean)",
      "summarize d_grad",
      'display "D_GRAD_MAX=" %16.10g r(max)',
      "summarize sc1",
      'display "SC1_N=" %12.0f r(N)',
      'display "SC1_MEAN=" %16.10g r(mean)',
      "capture noisily predict bad_eq, equation(hsgpa) target(hsgpa=3)",
      'display "BAD_RC=" _rc'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "HSGPA_HAT")))
  expect_manual_num_approx(res, "D_GRAD_MAX", 0, tol = 1e-8)
  expect_manual_num_approx(res, "D_FIX_MAX", 0, tol = 1e-10)
  expect_true(manual_num(res, "D_BASE_NOASF") > 1e-3)
  expect_true(is.finite(manual_num(res, "P_BASE_MEAN")))
  expect_true(abs(manual_num(res, "P_BASE_MEAN") - manual_num(res, "P_ASF_MEAN")) > 1e-3)
  expect_equal(manual_num(res, "SC1_N"), 2500)
  expect_manual_num_approx(res, "SC1_MEAN", 0, tol = 1e-3)
  expect_true(manual_num(res, "BAD_RC") != 0)
})
