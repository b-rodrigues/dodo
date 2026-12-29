# Stata 19 Extended Regression Models Reference Manual — eoprobit predict
# https://www.stata.com/manuals/ermeoprobitpredict.pdf

test_that("ERM manual 008 eoprobitpredict: pr, outlevel, xb, mean, pomean, te, tet, equation", {
  res <- run_manual_example(
    c(
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise c.grade, entreat(insured = grade i.workschool) select(select = i.insured i.regcheck) vce(robust)",
      "predict double p1 p2 p3 p4 p5",
      "generate double psum = p1 + p2 + p3 + p4 + p5",
      "predict double p3_alt, pr outlevel(3)",
      "predict double p1_alt, outlevel(#1)",
      "predict double xb_h, xb",
      "predict double mean_h, mean",
      "predict double po0_5 po1_5, pomean outlevel(5)",
      "predict double te_5, te outlevel(5)",
      "predict double tet_5, tet outlevel(5)",
      "predict double p_sel, equation(select) pr",
      "predict double p_ins, equation(insured) pr",
      "summarize psum",
      'display "PSUM_MEAN=" %16.10g r(mean)',
      'display "PSUM_SD=" %16.10g r(sd)',
      "generate double d3 = abs(p3 - p3_alt)",
      "summarize d3",
      'display "D3_MAX=" %16.10g r(max)',
      "generate double d1 = abs(p1 - p1_alt)",
      "summarize d1",
      'display "D1_MAX=" %16.10g r(max)',
      "summarize po0_5",
      'display "PO0_5=" %16.10g r(mean)',
      "summarize po1_5",
      'display "PO1_5=" %16.10g r(mean)',
      "summarize te_5",
      'display "TE_5=" %16.10g r(mean)',
      "summarize mean_h",
      'display "MEAN_H=" %16.10g r(mean)',
      "summarize p_sel",
      'display "P_SEL=" %16.10g r(mean)',
      "summarize p_ins",
      'display "P_INS=" %16.10g r(mean)'
    ),
    data = "womenhlth"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MEAN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_SD", 0.0, tol = 1e-6)
  expect_manual_num_approx(res, "D3_MAX", 0.0, tol = 1e-8)
  expect_manual_num_approx(res, "D1_MAX", 0.0, tol = 1e-8)
  expect_manual_num_approx(res, "PO0_5", 0.0989265, tol = 3e-3)
  expect_manual_num_approx(res, "PO1_5", 0.4325289, tol = 3e-3)
  expect_manual_num_approx(res, "TE_5", 0.3336024, tol = 3e-3)
  expect_true(manual_num(res, "MEAN_H") >= 1 && manual_num(res, "MEAN_H") <= 5)
  expect_true(manual_num(res, "P_SEL") > 0 && manual_num(res, "P_SEL") < 1)
  expect_true(manual_num(res, "P_INS") > 0 && manual_num(res, "P_INS") < 1)
})
