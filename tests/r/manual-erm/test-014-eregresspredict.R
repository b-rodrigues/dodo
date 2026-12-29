# Stata 19 Extended Regression Models Reference Manual — eregress predict
# https://www.stata.com/manuals/ermeregresspredict.pdf
#
# Verifies mean (default ASF), xb, expmean, asf/fixedasf/noasf, and target()
# vs manual variable replacement (from ermeregresspredict.pdf remarks).

test_that("ERM manual 014 eregresspredict: target() holds error fixed unlike replace", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      "predict double yhat_orig if e(sample)",
      "predict double yhat_target if e(sample), target(hsgpa=(hsgpa+1))",
      "predict double yhat_xb if e(sample), xb",
      "predict double yhat_fix if e(sample), fixedasf",
      "predict double yhat_noasf if e(sample), noasf",
      "predict double yhat_exp if e(sample), expmean",
      "clonevar hsgpa_orig = hsgpa",
      "replace hsgpa = hsgpa + 1",
      "predict double yhat_repl if e(sample)",
      "replace hsgpa = hsgpa_orig",
      "generate double d_target = yhat_target - yhat_orig",
      "generate double d_repl = yhat_repl - yhat_orig",
      "generate double d_fix = abs(yhat_fix - yhat_noasf)",
      "generate double d_xb = abs(yhat_xb - yhat_fix)",
      "summarize d_target",
      'display "D_TARGET=" %16.10g r(mean)',
      'display "D_TARGET_SD=" %16.10g r(sd)',
      "summarize d_repl",
      'display "D_REPL=" %16.10g r(mean)',
      "summarize d_fix",
      'display "D_FIX_MAX=" %16.10g r(max)',
      "summarize d_xb",
      'display "D_XB_MAX=" %16.10g r(max)',
      "summarize yhat_exp",
      'display "EXP_MEAN=" %16.10g r(mean)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  # target(hsgpa=(hsgpa+1)) shifts prediction by exactly b_hsgpa = 1.235868
  expect_manual_num_approx(res, "D_TARGET", 1.235868, tol = 1e-3)
  expect_manual_num_approx(res, "D_TARGET_SD", 0, tol = 1e-8)
  # replace hsgpa = hsgpa + 1 ALSO shifts e.hsgpa by +1, adding cov(e.gpa, e.hsgpa)/var(e.hsgpa)
  expected_repl <- 1.235868 + 0.2642138 * sqrt(0.1436991 / 0.0591597)
  expect_manual_num_approx(res, "D_REPL", expected_repl, tol = 2e-3)
  expect_manual_num_approx(res, "D_FIX_MAX", 0, tol = 1e-8)
  expect_manual_num_approx(res, "D_XB_MAX", 0, tol = 1e-8)
  expect_true(manual_num(res, "EXP_MEAN") > 0)
})
