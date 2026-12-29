# Stata 19 Extended Regression Models Reference Manual — eintreg predict
# https://www.stata.com/manuals/ermeintregpredict.pdf

test_that("ERM manual 005 eintregpredict: mean, xb, ystar, e, pr, expmean, target, fixedasf", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)",
      "predict double yhat_mean if e(sample), mean",
      "predict double yhat_xb if e(sample), xb",
      "predict double yhat_fix if e(sample), fixedasf",
      "predict double yhat_noasf if e(sample), noasf",
      "predict double yhat_ystar if e(sample), ystar(2, 4)",
      "predict double yhat_e if e(sample), e(2, 4)",
      "predict double yhat_pr if e(sample), pr(2, 4)",
      "predict double yhat_exp if e(sample), expmean",
      "predict double yhat_t if e(sample), target(hsgpa=(hsgpa+1))",
      "generate double diff_t = yhat_t - yhat_mean",
      "generate double diff_fix = yhat_fix - yhat_noasf",
      "generate double diff_xb_fix = yhat_xb - yhat_fix",
      "summarize diff_t",
      'display "DIFF_T=" %16.10g r(mean)',
      'display "DIFF_T_SD=" %16.10g r(sd)',
      "summarize diff_fix",
      'display "DIFF_FIX_MAX=" %16.10g max(abs(r(min)), abs(r(max)))',
      "summarize diff_xb_fix",
      'display "DIFF_XB_FIX_MAX=" %16.10g max(abs(r(min)), abs(r(max)))',
      "summarize yhat_pr",
      'display "PR_MIN=" %16.10g r(min)',
      'display "PR_MAX=" %16.10g r(max)',
      "summarize yhat_ystar",
      'display "YSTAR_MIN=" %16.10g r(min)',
      'display "YSTAR_MAX=" %16.10g r(max)',
      "summarize yhat_e",
      'display "E_MIN=" %16.10g r(min)',
      'display "E_MAX=" %16.10g r(max)',
      "summarize yhat_exp",
      'display "EXP_MIN=" %16.10g r(min)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "DIFF_T", 1.111672, tol = 1e-3)
  expect_manual_num_approx(res, "DIFF_T_SD", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_FIX_MAX", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_XB_FIX_MAX", 0, tol = 1e-8)
  expect_true(manual_num(res, "PR_MIN") >= 0 && manual_num(res, "PR_MAX") <= 1)
  expect_true(manual_num(res, "YSTAR_MIN") >= 2 && manual_num(res, "YSTAR_MAX") <= 4)
  expect_true(manual_num(res, "E_MIN") >= 2 && manual_num(res, "E_MAX") <= 4)
  expect_true(manual_num(res, "EXP_MIN") > 0)
})
