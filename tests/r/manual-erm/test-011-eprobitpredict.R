# Stata 19 Extended Regression Models Reference Manual — eprobit predict
# https://www.stata.com/manuals/ermeprobitpredict.pdf

test_that("ERM manual 011 eprobitpredict: pr, xb, pomean, te, tet, target, fixedasf, equation", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust)",
      "predict double pr_asf, pr",
      "predict double xb_a, xb",
      "predict double pr_fix, fixedasf",
      "predict double pr_noasf, noasf",
      "predict double po0 po1 po2, pomean",
      "predict double te1 te2, te",
      "predict double tet1 tet2, tet",
      "predict double pr_t1, pr target(exintensity=1)",
      "predict double pr_t1_fix, pr target(exintensity=1) fixedasf",
      "predict double pr_ex_p, equation(exintensity) pr outlevel(2)",
      "summarize po0",
      'display "PO0=" %16.10g r(mean)',
      "summarize po1",
      'display "PO1=" %16.10g r(mean)',
      "summarize po2",
      'display "PO2=" %16.10g r(mean)',
      "summarize te1",
      'display "TE1=" %16.10g r(mean)',
      "summarize te2",
      'display "TE2=" %16.10g r(mean)',
      "summarize tet1 if exintensity == 1",
      'display "TET1=" %16.10g r(mean)',
      "generate double d_fix = abs(pr_fix - pr_noasf)",
      "summarize d_fix",
      'display "D_FIX_MAX=" %16.10g r(max)',
      "generate double d_t1_fix = abs(pr_t1_fix - po1)",
      "summarize d_t1_fix",
      'display "D_T1_FIX_MAX=" %16.10g r(max)',
      "generate double d_t1_asf = abs(pr_t1 - po1)",
      "summarize d_t1_asf",
      'display "D_T1_ASF_MAX=" %16.10g r(max)',
      "summarize pr_t1",
      'display "PR_T1_MEAN=" %16.10g r(mean)',
      "summarize pr_ex_p",
      'display "PR_EX_P=" %16.10g r(mean)',
      "summarize pr_asf",
      'display "PR_ASF_MIN=" %16.10g r(min)',
      'display "PR_ASF_MAX=" %16.10g r(max)'
    ),
    data = "heartsm"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PO0", 0.7918941, tol = 3e-3)
  expect_manual_num_approx(res, "PO1", 0.5419335, tol = 3e-3)
  expect_manual_num_approx(res, "PO2", 0.5336232, tol = 3e-3)
  expect_manual_num_approx(res, "TE1", -0.2499606, tol = 3e-3)
  expect_manual_num_approx(res, "TE2", -0.2582709, tol = 3e-3)
  expect_manual_num_approx(res, "TET1", -0.2992132, tol = 3e-3)
  expect_manual_num_approx(res, "D_FIX_MAX", 0, tol = 1e-8)
  expect_manual_num_approx(res, "D_T1_FIX_MAX", 0, tol = 1e-8)
  expect_true(manual_num(res, "D_T1_ASF_MAX") > 0.01)
  expect_manual_num_approx(res, "PR_T1_MEAN", 0.5419335, tol = 5e-3)
  expect_true(manual_num(res, "PR_EX_P") > 0 && manual_num(res, "PR_EX_P") < 1)
  expect_true(manual_num(res, "PR_ASF_MIN") >= 0 && manual_num(res, "PR_ASF_MAX") <= 1)
})
