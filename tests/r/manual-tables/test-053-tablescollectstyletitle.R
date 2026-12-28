# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style title
# https://www.stata.com/manuals/tablescollectstyletitle.pdf
#
# Example 1: Customizing the font for the table title
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . quietly: collect _r_b: regress bpsystol i.agegrp
#   . quietly: collect _r_b: regress bpsystol i.agegrp i.sex
#   . collect title "Models for systolic blood pressure"
#   . collect style showbase off
#   . collect style header result, level(hide)
#   . collect layout (colname) (cmdset#result)
#   . collect style title, font(, italic)
#   . collect export table1.xlsx, replace
# Quick-start syntax also documents collect style title, latex(textbf) and
# collect style title, clear. Stored results: s(collection).

test_that("collectstyletitle: manual example styles and exports the table title", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      "quietly: collect _r_b: regress bpsystol i.agegrp i.sex",
      'collect title "Models for systolic blood pressure"',
      "collect style showbase off",
      "collect style header result, level(hide)",
      "collect layout (colname) (cmdset#result)",
      "collect style title, font(, italic)",
      'display "COLL=" s(collection)',
      "collect export table1.xlsx, replace",
      "collect style title, latex(textbf)",
      "collect export table2.tex",
      "collect style title, clear",
      'display "COLL2=" s(collection)'
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "COLL2"), "default")
  expect_manual_output_match(res, "Models for systolic blood pressure")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+2\\.89081\\s+2\\.916153")
  expect_manual_output_match(res, "70\\+\\s+30\\.82992\\s+30\\.93702")
  expect_manual_output_match(res, "Female\\s+-4\\.015163")
  expect_manual_output_match(res, "Intercept\\s+117\\.3466\\s+119\\.4303")
  expect_manual_output_no_match(res, "Coefficient")

  expect_true(file.exists(file.path(res$workdir, "table1.xlsx")))
  expect_manual_output_match(res, "exported to file table1\\.xlsx")
  expect_true(file.exists(file.path(res$workdir, "table2.tex")))
  if (file.exists(file.path(res$workdir, "table2.tex"))) {
    tex <- paste(readLines(file.path(res$workdir, "table2.tex"), warn = FALSE), collapse = "\n")
    expect_true(grepl("\\\\textbf\\{Models for systolic blood pressure\\}", tex))
  }
})

test_that("collectstyletitle: R oracle confirms the compared regression models", {
  d <- manual_read_df("nhanes2l")
  fit1 <- summary(lm(bpsystol ~ factor(agegrp), data = d))
  fit2 <- summary(lm(bpsystol ~ factor(agegrp) + factor(sex), data = d))
  expect_equal(unname(fit1$coefficients["factor(agegrp)2", 1]), 2.89081, tolerance = 5e-5)
  expect_equal(unname(fit2$coefficients["factor(agegrp)2", 1]), 2.916153, tolerance = 5e-5)
  expect_equal(unname(fit2$coefficients["factor(sex)2", 1]), -4.015163, tolerance = 5e-5)
  expect_equal(unname(fit2$coefficients["(Intercept)", 1]), 119.4303, tolerance = 5e-4)
})
