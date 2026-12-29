# Stata 19 Extended Regression Models Reference Manual — eprobit postestimation
# https://www.stata.com/manuals/ermeprobitpostestimation.pdf
#
# Full postestimation workflows from Examples 3a, 3b, 4b, and 5 (margins,
# marginsplot SVGs, estat teffects, and Wald tests).

test_that("ERM manual 010 eprobitpostestimation: Example 3a margins and marginsplots match manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp) vce(robust)",
      'display "M1_BEGIN"',
      "margins, at(hsgpa=generate(hsgpa)) at(hsgpa=generate(hsgpa+1)) subpop(if hsgpa <= 3) vce(unconditional)",
      'display "M2_BEGIN"',
      "margins, at(hsgpa=generate(hsgpa)) at(hsgpa=generate(hsgpa+1)) subpop(if hsgpa <= 3) contrast(at(r) nowald effects) vce(unconditional)",
      'display "M3_BEGIN"',
      "margins, at(hsgpa=generate(hsgpa)) at(hsgpa=generate(hsgpa+1)) subpop(if hsgpa <= 3) contrast(at(r) nowald effects) noatlegend vce(unconditional) over(incomegrp)",
      "marginsplot",
      'graph export "ex3a_fig1.svg", replace',
      "generate smpl = roommate==1 & (income < 3 | income > 10)",
      "generate byte hlincome = 1 if income < 3",
      "replace hlincome = 2 if income > 10",
      'label define hiloinc 1 "Income < $30,000" 2 "Income > $100,000"',
      "label values hlincome hiloinc",
      "margins, subpop(smpl) over(hsgpagrp hlincome) vce(unconditional)",
      "marginsplot",
      'graph export "ex3a_fig2.svg", replace',
      "margins, subpop(smpl) over(hsgpagrp hlincome) at(income=10) vce(unconditional)",
      "marginsplot",
      'graph export "ex3a_fig3.svg", replace'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M2_BEGIN")
  expect_manual_output_match(m1, "Subpop\\. no\\. obs\\s*=\\s*1,430")
  expect_manual_row_approx(m1, "^\\s*1\\s+", c(0.4315243, 0.0125571), tol = 2e-3, label = "ex3a m1 at1")
  expect_manual_row_approx(m1, "^\\s*2\\s+", c(0.7737483, 0.1057771), tol = 2e-3, label = "ex3a m1 at2")

  m2 <- manual_section(res, "M2_BEGIN", "M3_BEGIN")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)", c(0.342224, 0.1070061), tol = 2e-3, label = "ex3a m2 contrast")

  m3 <- manual_section(res, "M3_BEGIN")
  expect_manual_row_approx(m3, "<\\s*20K", c(0.3690987, 0.1367297), tol = 3e-3, label = "ex3a m3 <20K")
  expect_manual_row_approx(m3, "20[-–]\\s*39K", c(0.3698609, 0.1254644), tol = 3e-3, label = "ex3a m3 20-39K")
  expect_manual_row_approx(m3, "40[-–]\\s*59K", c(0.3516159, 0.1026905), tol = 3e-3, label = "ex3a m3 40-59K")
  expect_manual_row_approx(m3, "60[-–]\\s*79K", c(0.3094611, 0.0798654), tol = 3e-3, label = "ex3a m3 60-79K")
  expect_manual_row_approx(m3, "80[-–]\\s*99K", c(0.255203, 0.0572386), tol = 3e-3, label = "ex3a m3 80-99K")
  expect_manual_row_approx(m3, "100[-–]\\s*119K", c(0.1829494, 0.038826), tol = 3e-3, label = "ex3a m3 100-119K")
  expect_manual_row_approx(m3, "120[-–]\\s*139K", c(0.1238027, 0.0344788), tol = 3e-3, label = "ex3a m3 120-139K")
  expect_manual_row_approx(m3, "140K up", c(0.0485429, 0.0139112), tol = 3e-3, label = "ex3a m3 140K up")

  expect_manual_plot_saved(res, "ex3a_fig1.svg")
  expect_manual_plot_saved(res, "ex3a_fig2.svg")
  expect_manual_plot_saved(res, "ex3a_fig3.svg")
  expect_manual_plots_distinct(res, c("ex3a_fig1.svg", "ex3a_fig2.svg", "ex3a_fig3.svg"))
})

test_that("ERM manual 010 eprobitpostestimation: Example 3b estat teffects and marginsplots match manual", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eprobit graduate income i.roommate, endogenous(hsgpa = income i.hscomp) entreat(program = i.campus i.scholar income, pocorrelation) vce(robust)",
      'display "ATE_BEGIN"',
      "estat teffects",
      'display "ATET_BEGIN"',
      "estat teffects, atet",
      "margins, over(program incomegrp hsgpagrp) vce(unconditional)",
      "marginsplot, plot(program) xlabels(0 4 8 12)",
      'graph export "ex3b_fig1.svg", replace',
      "margins r.program, over(incomegrp hsgpagrp) vce(unconditional) contrast(nowald)",
      "marginsplot, by(hsgpagrp) xlabels(0 4 8 12)",
      'graph export "ex3b_fig2.svg", replace'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  ate <- manual_section(res, "ATE_BEGIN", "ATET_BEGIN")
  expect_manual_row_approx(ate, "\\(1 vs 0\\)", c(0.1053155, 0.0491882), tol = 3e-3, label = "ex3b ATE")
  atet <- manual_section(res, "ATET_BEGIN")
  expect_manual_output_match(atet, "Subpop\\. no\\. obs\\s*=\\s*1,352")
  expect_manual_row_approx(atet, "\\(1 vs 0\\)", c(0.1255127, 0.0674688), tol = 3e-3, label = "ex3b ATET")
  expect_manual_plot_saved(res, "ex3b_fig1.svg")
  expect_manual_plot_saved(res, "ex3b_fig2.svg")
  expect_manual_plots_distinct(res, c("ex3b_fig1.svg", "ex3b_fig2.svg"))
})

test_that("ERM manual 010 eprobitpostestimation: Example 4b and Example 5 match manual", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi, select(full = age bmi i.checkup) entreat(exercise = bmi i.gym) vce(robust)",
      'display "EX4B_ATET_BEGIN"',
      "estat teffects, atet",
      "eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust)",
      'display "T1_BEGIN"',
      "test 1.exintensity == 2.exintensity",
      'display "T2_BEGIN"',
      "test (1.exintensity == 2.exintensity) (1.exintensity#c.bmi == 2.exintensity#c.bmi) (1.exintensity#c.age == 2.exintensity#c.age)",
      'display "EX5_POM_BEGIN"',
      "estat teffects, pomean",
      'display "EX5_ATE_BEGIN"',
      "estat teffects",
      'display "EX5_ATET_BEGIN"',
      "estat teffects, atet",
      'display "EX5_M_ATET_BEGIN"',
      "margins r(0 1).exintensity, subpop(if exintensity == 1) vce(unconditional)",
      'display "EX5_CMP_BEGIN"',
      "margins, predict(te tlevel(Heavy)) predict(te tlevel(Moderate)) contrast(predict(r)) vce(unconditional)"
    ),
    data = "heartsm"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4b_atet <- manual_section(res, "EX4B_ATET_BEGIN", "T1_BEGIN")
  expect_manual_output_match(ex4b_atet, "Subpop\\. no\\. obs\\s*=\\s*291")
  expect_manual_row_approx(ex4b_atet, "\\(Yes vs No\\)", c(-0.2993399, 0.0773753), tol = 5e-3, label = "ex4b ATET")

  t1 <- manual_section(res, "T1_BEGIN", "T2_BEGIN")
  expect_manual_row_approx(t1, "chi2\\(\\s*1\\)\\s*=", 0.00, tol = 0.02, label = "ex5 test1 chi2")
  expect_manual_row_approx(t1, "Prob > chi2\\s*=", 0.9557, tol = 0.02, label = "ex5 test1 p")

  t2 <- manual_section(res, "T2_BEGIN", "EX5_POM_BEGIN")
  expect_manual_row_approx(t2, "chi2\\(\\s*3\\)\\s*=", 0.04, tol = 0.05, label = "ex5 test2 chi2")
  expect_manual_row_approx(t2, "Prob > chi2\\s*=", 0.9983, tol = 0.02, label = "ex5 test2 p")

  pom <- manual_section(res, "EX5_POM_BEGIN", "EX5_ATE_BEGIN")
  expect_manual_row_approx(pom, "^\\s*None\\s+", c(0.7918941, 0.0329342), tol = 3e-3, label = "ex5 POM None")
  expect_manual_row_approx(pom, "^\\s*Moderate\\s+", c(0.5419335, 0.0326336), tol = 3e-3, label = "ex5 POM Moderate")
  expect_manual_row_approx(pom, "^\\s*Heavy\\s+", c(0.5336232, 0.0767752), tol = 3e-3, label = "ex5 POM Heavy")

  ate <- manual_section(res, "EX5_ATE_BEGIN", "EX5_ATET_BEGIN")
  expect_manual_row_approx(ate, "None\\)", c(-0.2499606, 0.0507776), tol = 3e-3, occurrence = 1L, label = "ex5 ATE Moderate")
  expect_manual_row_approx(ate, "None\\)", c(-0.2582709, 0.0965797), tol = 3e-3, occurrence = 2L, label = "ex5 ATE Heavy")

  atet <- manual_section(res, "EX5_ATET_BEGIN", "EX5_M_ATET_BEGIN")
  expect_manual_output_match(atet, "subpopulation of first non-control treatment level assumed")
  expect_manual_output_match(atet, "Subpop\\. no\\. obs\\s*=\\s*201")
  expect_manual_row_approx(atet, "None\\)", c(-0.2992132, 0.0531572), tol = 3e-3, occurrence = 1L, label = "ex5 ATET Moderate")
  expect_manual_row_approx(atet, "None\\)", c(-0.309572, 0.100091), tol = 3e-3, occurrence = 2L, label = "ex5 ATET Heavy")

  m_atet <- manual_section(res, "EX5_M_ATET_BEGIN", "EX5_CMP_BEGIN")
  expect_manual_row_approx(m_atet, "Moderate", c(-0.2992132, 0.0531572), tol = 3e-3, label = "ex5 margins ATET")

  cmp <- manual_section(res, "EX5_CMP_BEGIN")
  expect_manual_row_approx(cmp, "\\(2 vs 1\\)", c(0.0083103, 0.0722814), tol = 3e-3, label = "ex5 contrast predict(r)")
})
