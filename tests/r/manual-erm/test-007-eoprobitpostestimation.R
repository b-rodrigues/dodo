# Stata 19 Extended Regression Models Reference Manual — eoprobit postestimation
# https://www.stata.com/manuals/ermeoprobitpostestimation.pdf
#
# Examples 6b and 9 estat teffects workflows (plus Example 6a estat teffects).

test_that("ERM manual 007 eoprobitpostestimation: Example 6b estat teffects pomean and ate match manual", {
  res <- run_manual_example(
    c(
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise c.grade, entreat(insured = grade i.workschool) select(select = i.insured i.regcheck) vce(robust)",
      'display "POM_BEGIN"',
      "estat teffects, pomean",
      'display "ATE_BEGIN"',
      "estat teffects"
    ),
    data = "womenhlth"
  )

  expect_identical(res$status, 0L, info = res$output)

  pom <- manual_section(res, "POM_BEGIN", "ATE_BEGIN")
  expect_manual_output_match(pom, "POmean_Pr1: Pr\\(health=1=Poor\\)")
  expect_manual_output_match(pom, "POmean_Pr5: Pr\\(health=5=Excellent\\)")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.1028382, 0.0327177), tol = 3e-3, occurrence = 1L, label = "ex6b POmean Pr1 No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.0058955, 0.0033611), tol = 3e-3, occurrence = 1L, label = "ex6b POmean Pr1 Yes")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.2621517, 0.0479497), tol = 3e-3, occurrence = 2L, label = "ex6b POmean Pr2 No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.0618234, 0.0116191), tol = 3e-3, occurrence = 2L, label = "ex6b POmean Pr2 Yes")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.3216819, 0.0259933), tol = 3e-3, occurrence = 3L, label = "ex6b POmean Pr3 No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.1759926, 0.0100741), tol = 3e-3, occurrence = 3L, label = "ex6b POmean Pr3 Yes")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.2144017, 0.0402798), tol = 3e-3, occurrence = 4L, label = "ex6b POmean Pr4 No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.3237595, 0.009282), tol = 3e-3, occurrence = 4L, label = "ex6b POmean Pr4 Yes")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.0989265, 0.0521147), tol = 3e-3, occurrence = 5L, label = "ex6b POmean Pr5 No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.4325289, 0.0165829), tol = 3e-3, occurrence = 5L, label = "ex6b POmean Pr5 Yes")

  ate <- manual_section(res, "ATE_BEGIN")
  expect_manual_output_match(ate, "ATE_Pr1: Pr\\(health=1=Poor\\)")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.0969427, 0.0333853), tol = 3e-3, occurrence = 1L, label = "ex6b ATE Pr1")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.2003283, 0.0552089), tol = 3e-3, occurrence = 2L, label = "ex6b ATE Pr2")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.1456893, 0.0322109), tol = 3e-3, occurrence = 3L, label = "ex6b ATE Pr3")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(0.1093578, 0.0437353), tol = 3e-3, occurrence = 4L, label = "ex6b ATE Pr4")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(0.3336024, 0.0637745), tol = 3e-3, occurrence = 5L, label = "ex6b ATE Pr5")
})

test_that("ERM manual 007 eoprobitpostestimation: Example 9 xteoprobit estat teffects matches manual", {
  res <- run_manual_example(
    c(
      'use "womenhlthre.dta", clear',
      "xtset personid year",
      "xteoprobit health exercise grade, entreat(insured = grade i.workschool) vce(robust)",
      'display "ATE9_BEGIN"',
      "estat teffects"
    ),
    data = "womenhlthre"
  )

  expect_identical(res$status, 0L, info = res$output)
  ate <- manual_section(res, "ATE9_BEGIN")
  expect_manual_output_match(ate, "adjusted for 1,800 clusters in personid")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.1761541, 0.0279001), tol = 5e-3, occurrence = 1L, label = "ex9 ATE Pr1")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.1731894, 0.0227877), tol = 5e-3, occurrence = 2L, label = "ex9 ATE Pr2")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(-0.0607013, 0.0127344), tol = 5e-3, occurrence = 3L, label = "ex9 ATE Pr3")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(0.1145319, 0.0214062), tol = 5e-3, occurrence = 4L, label = "ex9 ATE Pr4")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(0.2955128, 0.0345022), tol = 5e-3, occurrence = 5L, label = "ex9 ATE Pr5")
})
