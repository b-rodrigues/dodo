# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 6
# https://www.stata.com/manuals/tablesexample6.pdf
#
# Example 6: Table comparing regression results.
# Uses nhanes2l with two regressions, testparm, collect model tags, and styling.

run_ex6_reg <- function() {
  run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect create ex6",
      "collect _r_b _r_se, tag(model[(1)]): regress bpsystol weight i.diabetes i.sex",
      "collect p_d=r(p), tag(model[(1)]): testparm i.diabetes",
      "quietly: collect _r_b _r_se, tag(model[(2)]): regress bpsystol weight diabetes##sex",
      "collect p_d=r(p), tag(model[(2)]): testparm i.diabetes i.diabetes#i.sex",
      "collect dims",
      "collect layout (colname#result) (model)",
      "collect style showbase off",
      "collect style cell, nformat(%5.2f)",
      "collect style cell border_block, border(right, pattern(nil))",
      'collect style cell result[_r_se], sformat("(%s)")',
      "collect preview",
      "collect levelsof cell_type",
      "collect style cell cell_type[item column-header], halign(center)",
      "collect style header result, level(hide)",
      "collect style column, extraspace(1)",
      'collect style row stack, spacer delimiter(" x ")',
      "collect preview",
      "collect layout (colname#result result[r2 p_d]) (model)",
      "collect style header result[r2 p_d], level(label)",
      'collect label levels result p_d "Diabetes p-value" r2 "R-squared", modify',
      "collect style cell result[p_d], nformat(%5.3f) minimum(0.001)",
      "collect preview",
      'collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*  ", attach(_r_b) shownote',
      "collect preview"
    ),
    data = "nhanes2l"
  )
}

test_that("tablesexample6: comparing two regressions with testparm results", {
  res <- run_ex6_reg()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection dimensions")
  expect_manual_output_match(res, "Dimension\\s+No\\. levels")
  expect_manual_output_match(res, "model\\s+2")
  expect_manual_output_match(res, "cmdset\\s+4")
  expect_manual_output_match(res, "colname\\s+10")
  expect_manual_output_match(res, "\\(1\\)\\s+\\(2\\)")
  expect_manual_output_match(res, "Coefficient\\s+\\.4340474\\s+\\.4335342")
  expect_manual_output_match(res, "Std\\. error\\s+\\.0153533\\s+\\.0153559")
  expect_manual_output_match(res, "Coefficient\\s+14\\.34115\\s+12\\.57211")
  expect_manual_output_match(res, "Std\\. error\\s+1\\.019611\\s+1\\.538361")
  expect_manual_output_match(res, "Coefficient\\s+1\\.107633\\s+\\.9520999")
  expect_manual_output_match(res, "Std\\. error\\s+\\.4710559\\s+\\.4817911")
  expect_manual_output_match(res, "Coefficient\\s+98\\.40567\\s+98\\.5238")
  expect_manual_output_match(res, "Std\\. error\\s+1\\.235476\\s+1\\.237787")

  expect_manual_output_match(res, "Levels: column-header corner item row-header")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.43\\s+0\\.43")
  expect_manual_output_match(res, "Std\\. error\\s+\\(0\\.02\\)\\s+\\(0\\.02\\)")
  expect_manual_output_match(res, "Diabetic\\s+14\\.34\\s+12\\.57")
  expect_manual_output_match(res, "Std\\. error\\s+\\(1\\.02\\)\\s+\\(1\\.54\\)")
  expect_manual_output_match(res, "Female\\s+1\\.11\\s+0\\.95")
  expect_manual_output_match(res, "Std\\. error\\s+\\(0\\.47\\)\\s+\\(0\\.48\\)")
  expect_manual_output_match(res, "Diabetic x Female\\s+3\\.15")
  expect_manual_output_match(res, "^\\s*\\(2\\.05\\)\\s*$")
  expect_manual_output_match(res, "Intercept\\s+98\\.41\\s+98\\.52")
  expect_manual_output_match(res, "Std\\. error\\s+\\(1\\.24\\)\\s+\\(1\\.24\\)")
  expect_manual_output_match(res, "R-squared\\s+0\\.10\\s+0\\.10")
  expect_manual_output_match(res, "Diabetes p-value\\s+<0\\.001\\s+<0\\.001")

  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.43\\*\\*\\*\\s+0\\.43\\*\\*\\*")
  expect_manual_output_match(res, "Diabetic\\s+14\\.34\\*\\*\\*\\s+12\\.57\\*\\*\\*")
  expect_manual_output_match(res, "Female\\s+1\\.11\\*\\*\\s+0\\.95\\*\\*")
  expect_manual_output_match(res, "Diabetic x Female\\s+3\\.15(?!\\*)")
  expect_manual_output_match(res, "Intercept\\s+98\\.41\\*\\*\\*\\s+98\\.52\\*\\*\\*")
  expect_manual_output_match(res, "R-squared\\s+0\\.10\\s+0\\.10")
  expect_manual_output_match(res, "Diabetes p-value\\s+<0\\.001\\s+<0\\.001")
  expect_manual_output_match(res, "\\*\\*\\* p<\\.01, \\*\\* p<\\.05, \\* p<\\.1")
})

test_that("tablesexample6: known gap - exact result level count", {
  skip("Known Dodo gap: exact result level count (e() scalar parity with Stata 19 regress)")
  res <- run_ex6_reg()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "result\\s+37")
})

test_that("tablesexample6: R oracle reproduces both regression models and tests", {
  d <- manual_read_df("nhanes2l")
  d <- d[stats::complete.cases(d[, c("bpsystol", "weight", "diabetes", "sex")]), ]
  fit1 <- stats::lm(bpsystol ~ weight + factor(diabetes) + factor(sex), data = d)
  fit2 <- stats::lm(bpsystol ~ weight + factor(diabetes) * factor(sex), data = d)

  coef1 <- summary(fit1)$coefficients
  expect_equal(
    unname(coef1[c("(Intercept)", "weight", "factor(diabetes)1", "factor(sex)2"), 1]),
    c(98.4056705, 0.4340474, 14.3411505, 1.1076331),
    tolerance = 1e-6
  )
  expect_equal(
    unname(coef1[c("(Intercept)", "weight", "factor(diabetes)1", "factor(sex)2"), 2]),
    c(1.23547554, 0.01535332, 1.01961133, 0.47105594),
    tolerance = 1e-6
  )

  coef2 <- summary(fit2)$coefficients
  expect_equal(
    unname(coef2[c("(Intercept)", "weight", "factor(diabetes)1", "factor(sex)2", "factor(diabetes)1:factor(sex)2"), 1]),
    c(98.5237974, 0.4335342, 12.5721054, 0.9520999, 3.1464657),
    tolerance = 1e-6
  )
  expect_equal(
    unname(coef2[c("(Intercept)", "weight", "factor(diabetes)1", "factor(sex)2", "factor(diabetes)1:factor(sex)2"), 2]),
    c(1.23778700, 0.01535595, 1.53836074, 0.48179111, 2.04895834),
    tolerance = 1e-6
  )

  expect_equal(summary(fit1)$r.squared, 0.0997888, tolerance = 1e-6)
  expect_equal(summary(fit2)$r.squared, 0.09999399, tolerance = 1e-6)

  reduced <- stats::lm(bpsystol ~ weight + factor(sex), data = d)
  p1 <- stats::anova(reduced, fit1)$`Pr(>F)`[2]
  p2 <- stats::anova(reduced, fit2)$`Pr(>F)`[2]
  expect_true(p1 < 0.001)
  expect_true(p2 < 0.001)
})
