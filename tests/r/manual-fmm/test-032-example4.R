# Stata 19 Finite Mixture Models Reference Manual — Example 4
# https://www.stata.com/manuals/fmmexample4.pdf
#
# Mixture cure model for survival data on lenses.dta (N = 770, 415 failures):
#   stset t, failure(fail)
#   fmm: (pointmass fail) (streg inclength i.sex age10, distribution(weibull))
#   predict pprob2, classposterior class(2.Class)
#   sort fail, stable
#   list fail pprob2 in 1/10
#   generate prfail = pprob2 > .5
#   tabulate prfail fail

test_that("FMM manual 032 example 4: lenses.dta Weibull mixture cure model", {
  res <- run_manual_example(
    c(
      'use "lenses.dta", clear',
      "stset t, failure(fail)",
      'display "FIT_BEGIN"',
      "fmm: (pointmass fail) (streg inclength i.sex age10, distribution(weibull))",
      'display "FIT_END"',
      "predict pprob2, classposterior class(2.Class)",
      "sort fail, stable",
      'display "LIST_BEGIN"',
      "list fail pprob2 in 1/10",
      'display "LIST_END"',
      "generate prfail = pprob2 > .5",
      'display "TAB_BEGIN"',
      "tabulate prfail fail",
      'display "TAB_END"'
    ),
    data = "lenses"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  expect_manual_output_match(fit, "Finite mixture model\\s+Number of obs\\s*=\\s*770")
  expect_manual_row_approx(fit, "^\\s*Log likelihood\\s*=", -1980.1495, tol = 1e-3)
  expect_manual_output_match(fit, "1\\.Class\\s+\\(base outcome\\)")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(1.01863, 0.2703434, 3.77, 0.000, 0.4887664, 1.548493), tol = 1e-3, label = "2.Class _cons")
  expect_manual_output_match(fit, "Response:\\s+_t\\s+No\\. of failures\\s*=\\s*415")
  expect_manual_output_match(fit, "Model:\\s+streg, dist\\(weibull\\)\\s+Time at risk\\s*=\\s*20,133\\.47")
  expect_manual_row_approx(fit, "^\\s*inclength\\s+", c(-0.5922698, 0.2273662, -2.60, 0.009, -1.037899, -0.1466402), tol = 1e-3, label = "inclength")
  expect_manual_row_approx(fit, "^\\s*male\\s+", c(0.3314051, 0.1259957, 2.63, 0.009, 0.0844581, 0.5783522), tol = 1e-3, label = "sex male")
  expect_manual_row_approx(fit, "^\\s*age10\\s+", c(0.1600672, 0.032798, 4.88, 0.000, 0.0957843, 0.2243502), tol = 1e-3, label = "age10")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(-4.939691, 0.940024, -5.25, 0.000, -6.782104, -3.097278), tol = 5e-3, label = "streg _cons")
  expect_manual_row_approx(fit, "^\\s*ln_p\\s+", c(0.4683771, 0.058332, 0.3540485, 0.5827056), tol = 1e-3, label = "ln_p")

  lst <- manual_section(res, "LIST_BEGIN", "LIST_END")
  exp_pprob <- c(0.2569577, 0.4447927, 0.3233174, 0.4677424, 0.4549083,
                 0.4183038, 0.3161573, 0.4540032, 0.2782425, 0.5745969)
  for (i in 1:10) {
    expect_manual_row_approx(lst, sprintf("^\\s*%d\\.\\s+", i), c(0, exp_pprob[i]), tol = 2e-3, label = paste("pprob2 obs", i))
  }

  tab <- manual_section(res, "TAB_BEGIN", "TAB_END")
  expect_manual_row_approx(tab, "^\\s*0\\s+(?:\\|\\s*)?", c(257, 0, 257), tol = 0, label = "tab prfail=0")
  expect_manual_row_approx(tab, "^\\s*1\\s+(?:\\|\\s*)?", c(98, 415, 513), tol = 0, label = "tab prfail=1")
  expect_manual_row_approx(tab, "^\\s*Total\\s+(?:\\|\\s*)?", c(355, 415, 770), tol = 0, label = "tab Total")
})
