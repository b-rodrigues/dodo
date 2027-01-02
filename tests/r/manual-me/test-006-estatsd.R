# Stata 19 Multilevel Mixed-Effects Reference Manual — estat sd
# https://www.stata.com/manuals/meestatsd.pdf
#
# Cross-referenced example:
# - Example 1 in [ME] mixed postestimation (pig.dta)

test_that("ME manual 006 estat sd: pig.dta standard deviations and correlations match manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "SD_BEGIN"',
      'estat sd',
      'display "SD_POST_BEGIN"',
      'estat sd, post',
      'display "POST_CMD=" e(cmd)'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  sd <- manual_section(res, "SD_BEGIN", "SD_POST_BEGIN")
  expect_manual_output_match(sd, "Random-effects parameters")
  expect_manual_output_match(sd, "id:\\s+Unstructured")
  expect_manual_row_approx(sd, "sd\\(week\\)", c(0.6095286, 0.0666874, 0.4918874, 0.7553052), tol = 1e-3, label = "sd(week)")
  expect_manual_row_approx(sd, "sd\\(_cons\\)", c(2.612157, 0.2997895, 2.085976, 3.271064), tol = 2e-3, label = "sd(_cons)")
  expect_manual_row_approx(sd, "corr\\(week,_cons\\)", c(-0.0618257, 0.1575911, -0.3557072, 0.243182), tol = 2e-3, label = "corr(week,_cons)")
  expect_manual_row_approx(sd, "sd\\(Residual\\)", c(1.263657, 0.0487466, 1.171638, 1.362903), tol = 1e-3, label = "sd(Residual)")

  post <- manual_section(res, "SD_POST_BEGIN")
  expect_equal(manual_tag(post, "POST_CMD"), "estat sd")
})
