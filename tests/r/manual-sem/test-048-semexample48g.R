# Stata 19 Structural Equation Modeling Reference Manual — Example 48g
# https://www.stata.com/manuals/semexample48g.pdf
#
# Loglogistic survival model with censored and truncated data (gsem_diet.dta)

test_that("SEM Example 48g: loglogistic survival model with censoring and left-truncation", {
  res <- run_manual_example(
    c(
      'use "gsem_diet.dta", clear',
      "stset dox, failure(fail) origin(time dob) enter(time doe) id(id) scale(365.25)",
      "list dob doe dox fail _t0 _t _d _st if id == 1",
      'display "EX48_FIT"',
      "gsem (_t <- energy job height weight, family(loglogistic, failure(_d) ltruncated(_t0)))",
      'display "EX48_LL=" %16.8f e(ll)',
      'display "EX48_N=" e(N)',
      'display "EX48_EF"',
      "estat eform"
    ),
    data = "gsem_diet"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX48_FIT", "EX48_EF")
  expect_manual_num_approx(res, "EX48_N", 332, tol = 0)
  expect_manual_num_approx(res, "EX48_LL", -378.82795, tol = 0.2)
  expect_manual_row_approx(f, "^\\s*energy\\s+", c(0.0694548, 0.0583516), tol = 5e-3, label = "energy")
  expect_manual_row_approx(f, "^\\s*height\\s+", c(0.0107453, 0.0047026), tol = 2e-3, label = "height")
  expect_manual_row_approx(f, "^\\s*_cons\\s+", c(2.210313, 0.7830543), tol = 0.05, label = "_cons")
  expect_manual_row_approx(f, "logs", c(-1.818008, 0.1701509), tol = 0.02, label = "logs")

  ef <- manual_section(res, "EX48_EF")
  expect_manual_row_approx(ef, "^\\s*height\\s+", c(1.010803, 0.0047534), tol = 2e-3, label = "TR height")
})
