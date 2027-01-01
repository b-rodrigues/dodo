# Stata 19 Multilevel Mixed-Effects Reference Manual — meprobit postestimation
# https://www.stata.com/manuals/memeprobitpostestimation.pdf
#
# Worked example:
# - Example 1: Predicting random effects and estimating intraclass correlations (towerlondon.dta)

test_that("ME manual 027 meprobit postestimation: Example 1 towerlondon.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'meprobit dtlm difficulty i.group || family: || subject:',
      'predict pr',
      'predict re*, reffects',
      'display "LIST_BEGIN"',
      'list family subject dtlm pr re1 re2 if family==16, sepby(subject)',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)

  lst <- manual_section(res, "LIST_BEGIN", "ICC_BEGIN")
  expect_manual_row_approx(lst, "^\\s*208\\.\\s+", c(16, 5, 1, 0.5301687, 0.5051272, 0.1001124), tol = 3e-3, label = "obs 208")
  expect_manual_row_approx(lst, "^\\s*211\\.\\s+", c(16, 34, 1, 0.8876646, 0.5051272, 0.7798247), tol = 3e-3, label = "obs 211")
  expect_manual_row_approx(lst, "^\\s*214\\.\\s+", c(16, 35, 0, 0.6561904, 0.5051272, -0.0322885), tol = 3e-3, label = "obs 214")
  expect_manual_row_approx(lst, "^\\s*216\\.\\s+", c(16, 35, 0, 0.071612, 0.5051272, -0.0322885), tol = 3e-3, label = "obs 216")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_row_approx(icc, "^\\s*family\\s+", c(0.1352637, 0.1050492, 0.0261998, 0.4762821), tol = 3e-3, label = "family icc")
  expect_manual_row_approx(icc, "^\\s*subject\\|family\\s+", c(0.3622485, 0.0877459, 0.2124808, 0.5445812), tol = 3e-3, label = "subject icc")
})
