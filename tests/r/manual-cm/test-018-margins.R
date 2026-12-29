# Stata 19 Choice Models Reference Manual — margins
# https://www.stata.com/manuals/cmmargins.pdf

test_that("CM manual 018 margins: example 1 case-specific margins and outcome contrasts", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      "xtile income_cat = income, nquantiles(4)",
      "cmclogit purchase dealers, casevars(i.gender i.income_cat)",
      'display "EX1_MARGINS"',
      "margins income_cat",
      'display "R_K_ALT=" r(k_alt)',
      'display "R_ALTVAR=" r(altvar)',
      'display "EX1_CONTRAST"',
      "margins income_cat, contrast",
      'display "EX1_AR"',
      "margins ar.income_cat, outcome(European)",
      'display "EX1_OUTC_R"',
      "margins income_cat, contrast(outcomecontrast(r._outcome))",
      'display "EX1_OUTC_12"',
      "margins income_cat, contrast(outcomecontrast(r(1/2)._out))"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sm <- manual_section(res, "EX1_MARGINS", "EX1_CONTRAST")
  expect_manual_output_match(sm, "Predictive margins")
  expect_manual_row_approx(sm, "^\\s*American#1\\s+", c(0.4941932, 0.0345185, 14.32, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*American#4\\s+", c(0.3850117, 0.0335619, 11.47, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Japanese#1\\s+", c(0.3237821, 0.0328847, 9.85, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Japanese#3\\s+", c(0.4165363, 0.0340384, 12.24, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*European#1\\s+", c(0.0971881, 0.0181104, 5.37, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*European#4\\s+", c(0.2021599, 0.0277523, 7.28, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Korean#1\\s+", c(0.0848366, 0.0194847, 4.35, 0.000), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Korean#4\\s+", c(0.023633, 0.0103463, 2.28, 0.022), tol = 1e-4)
  expect_equal(manual_num(sm, "R_K_ALT"), 4)
  expect_equal(manual_tag(sm, "R_ALTVAR"), "car")

  sc <- manual_section(res, "EX1_CONTRAST", "EX1_AR")
  expect_manual_row_approx(sc, "^\\s*American\\s+", c(3, 8.50, 0.0368), tol = 0.02)
  expect_manual_row_approx(sc, "^\\s*Japanese\\s+", c(3, 5.33, 0.1493), tol = 0.02)
  expect_manual_row_approx(sc, "^\\s*European\\s+", c(3, 11.93, 0.0076), tol = 0.02)
  expect_manual_row_approx(sc, "^\\s*Korean\\s+", c(3, 9.00, 0.0293), tol = 0.02)
  expect_manual_row_approx(sc, "^\\s*Joint\\s+", c(9, 27.52, 0.0011), tol = 0.05)

  sar <- manual_section(res, "EX1_AR", "EX1_OUTC_R")
  expect_manual_output_match(sar, "Outcome:\\s+European")
  expect_manual_row_approx(sar, "\\(2 vs 1\\)\\s+", c(1, 2.42, 0.1199), tol = 0.02)
  expect_manual_row_approx(sar, "\\(3 vs 2\\)\\s+", c(1, 0.25, 0.6152), tol = 0.02)
  expect_manual_row_approx(sar, "\\(4 vs 3\\)\\s+", c(1, 0.73, 0.3934), tol = 0.02)
  expect_manual_row_approx(sar, "Joint\\s+", c(3, 11.93, 0.0076), tol = 0.02)
  expect_manual_row_approx(sar, "\\(2 vs 1\\)\\s+", c(0.0534335, 0.0343615, -0.0139138, 0.1207808), tol = 1e-4)
  expect_manual_row_approx(sar, "\\(3 vs 2\\)\\s+", c(0.0192472, 0.0382871, -0.0557941, 0.0942885), tol = 1e-4)
  expect_manual_row_approx(sar, "\\(4 vs 3\\)\\s+", c(0.032291, 0.0378334, -0.0418611, 0.1064432), tol = 1e-4)

  sor <- manual_section(res, "EX1_OUTC_R", "EX1_OUTC_12")
  expect_manual_row_approx(sor, "\\(Japanese vs American\\)\\s+\\(joint\\)\\s+", c(3, 8.07, 0.0446), tol = 0.02)
  expect_manual_row_approx(sor, "\\(European vs American\\)\\s+\\(joint\\)\\s+", c(3, 13.16, 0.0043), tol = 0.02)
  expect_manual_row_approx(sor, "\\(Korean vs American\\)\\s+\\(joint\\)\\s+", c(3, 2.28, 0.5167), tol = 0.02)
  expect_manual_row_approx(sor, "^\\s*Joint\\s+", c(9, 27.52, 0.0011), tol = 0.05)

  so12 <- manual_section(res, "EX1_OUTC_12")
  expect_manual_row_approx(so12, "_outcome#income_cat\\s+", c(3, 8.07, 0.0446), tol = 0.02)
})

test_that("CM manual 018 margins: example 2 alt-specific, altsubpop, subpop, noesample", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      "xtile income_cat = income, nquantiles(4)",
      "quietly cmclogit purchase dealers, casevars(i.gender i.income_cat)",
      'display "EX2_M"',
      "margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) alternative(Korean)",
      'display "EX2_C"',
      "margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) alternative(Korean) contrast(atcontrast(r))",
      "quietly cmchoiceset, generate(choiceset)",
      'display "EX2_ALTSUB"',
      "margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) alternative(Korean) outcome(_all, altsubpop)",
      'display "EX2_ALTSUB_C"',
      "margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) alternative(Korean) contrast(atcontrast(r)) outcome(_all, altsubpop)",
      'display "EX2_SUBPOP"',
      'margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) alternative(Korean) contrast(atcontrast(r) nowald) subpop(if choiceset=="1 2 3 4":choiceset)',
      'display "EX2_NOESAMPLE"',
      'expand 2 if choiceset=="1 2 3":choiceset & car==3, gen(new)',
      "replace car = 4 if new==1",
      "replace dealers = 0 if new==1",
      "cmchoiceset",
      "margins, at(dealers=generate(dealers+1)) alternative(Korean) noesample"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sm <- manual_section(res, "EX2_M", "EX2_C")
  expect_manual_row_approx(sm, "^\\s*American#1\\s+", c(0.4361949, 0.0167567), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*American#2\\s+", c(0.4352739, 0.0167586), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Korean#1\\s+", c(0.0464037, 0.0069344), tol = 1e-4)
  expect_manual_row_approx(sm, "^\\s*Korean#2\\s+", c(0.0482858, 0.007271), tol = 1e-4)

  sc <- manual_section(res, "EX2_C", "EX2_ALTSUB")
  expect_manual_row_approx(sc, "\\(2 vs 1\\)\\s+American\\s+", c(1, 2.65, 0.1036), tol = 0.02)
  expect_manual_row_approx(sc, "\\(2 vs 1\\)\\s+Korean\\s+", c(1, 2.64, 0.1041), tol = 0.02)
  expect_manual_row_approx(sc, "\\(2 vs 1\\)\\s+Korean\\s+", c(0.001882, 0.001158), tol = 1e-4)

  sa <- manual_section(res, "EX2_ALTSUB", "EX2_ALTSUB_C")
  expect_manual_row_approx(sa, "^\\s*American#1\\s+", c(0.4361949, 0.0167567), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*Korean#1\\s+", c(0.0817996, 0.0122239), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*Korean#2\\s+", c(0.0851172, 0.0128173), tol = 1e-4)

  sac <- manual_section(res, "EX2_ALTSUB_C", "EX2_SUBPOP")
  expect_manual_row_approx(sac, "\\(2 vs 1\\)\\s+Korean\\s+", c(0.0033176, 0.0020412), tol = 1e-4)

  ss <- manual_section(res, "EX2_SUBPOP", "EX2_NOESAMPLE")
  expect_manual_output_match(ss, "Subpop\\. no\\. obs\\s*=\\s*1,956")
  expect_manual_row_approx(ss, "\\(2 vs 1\\)\\s+American\\s+", c(-0.0016235, 0.0009974), tol = 1e-4)
  expect_manual_row_approx(ss, "\\(2 vs 1\\)\\s+Korean\\s+", c(0.0033176, 0.0020412), tol = 1e-4)

  sn <- manual_section(res, "EX2_NOESAMPLE")
  expect_manual_row_approx(sn, "^\\s*1 2 3 4\\s+", c(885, 100.00, 100.00), tol = 0.01)
  expect_manual_output_match(sn, "Number of obs\\s*=\\s*3,448")
  expect_manual_row_approx(sn, "^\\s*American\\s+", c(0.4177746, 0.0169372), tol = 1e-4)
  expect_manual_row_approx(sn, "^\\s*Japanese\\s+", c(0.3532169, 0.0160733), tol = 1e-4)
  expect_manual_row_approx(sn, "^\\s*European\\s+", c(0.1454895, 0.0117044), tol = 1e-4)
  expect_manual_row_approx(sn, "^\\s*Korean\\s+", c(0.0835189, 0.0124662), tol = 1e-4)
})

test_that("CM manual 018 margins: examples 3-4 cmmprobit contrast, post, test, r(L), marginsplot", {
  res <- run_manual_example(
    c(
      'use "travel.dta", clear',
      "cmset id mode",
      "xtile cost_cat = travelcost, nquantiles(3)",
      'display "EX3_FIT"',
      "cmmprobit choice i.cost_cat termtime, casevars(income)",
      "estimates store ourmodel",
      'display "EX3_R"',
      "margins r.cost_cat, alternative(Train) outcome(Air)",
      'display "EX3_CONTRAST"',
      "margins cost_cat, contrast",
      "matrix list r(L)",
      'display "EX3_POST"',
      "margins cost_cat, post",
      "estimates store ourmargins",
      "test (1._outcome#2.mode#1.cost_cat = 1._outcome#2.mode#2.cost_cat) (1._outcome#2.mode#1.cost_cat = 1._outcome#2.mode#3.cost_cat)",
      'display "T1_CHI2=" %12.6f r(chi2)',
      'display "T1_P=" %12.6f r(p)',
      "estimates restore ourmodel",
      'display "EX3_OUTC_AIR"',
      "margins r.cost_cat, alternative(Air) outcome(Train Air) contrast(outcomecontrast(r))",
      'display "EX3_OUTC_ALL"',
      "margins cost_cat, contrast(outcomecontrast(r))",
      "matrix list r(L)",
      "estimates restore ourmargins",
      "test (1._outcome#1.mode#1.cost_cat - 1._outcome#1.mode#2.cost_cat = 2._outcome#1.mode#1.cost_cat - 2._outcome#1.mode#2.cost_cat) (1._outcome#1.mode#1.cost_cat - 1._outcome#1.mode#3.cost_cat = 2._outcome#1.mode#1.cost_cat - 2._outcome#1.mode#3.cost_cat)",
      'display "T2_CHI2=" %12.6f r(chi2)',
      'display "T2_P=" %12.6f r(p)',
      'display "EX4_PLOT"',
      "estimates restore ourmodel",
      "margins, at(income=(2 5(5)70 72))",
      "marginsplot",
      'graph export "cm_mplot1.svg", replace',
      "marginsplot, xlabel(0(10)80) recast(line) recastci(rarea) ciopts(color(%50)) plotopts(lwidth(medthick))",
      'graph export "cm_mplot2.svg", replace'
    ),
    data = "travel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sf <- manual_section(res, "EX3_FIT", "EX3_R")
  expect_manual_output_match(sf, "Integration points:\\s+601")
  expect_manual_output_match(sf, "Log simulated-likelihood\\s*=\\s*-190\\.3")

  sr <- manual_section(res, "EX3_R", "EX3_CONTRAST")
  expect_manual_row_approx(sr, "\\(2 vs 1\\)\\s+", c(1, 1.00, 0.3184), tol = 0.08)
  expect_manual_row_approx(sr, "\\(3 vs 1\\)\\s+", c(1, 1.52, 0.2176), tol = 0.08)
  expect_manual_row_approx(sr, "Joint\\s+", c(2, 6.49, 0.0390), tol = 0.3)
  expect_manual_row_approx(sr, "\\(2 vs 1\\)\\s+", c(-0.0153519, 0.015386), tol = 0.005)
  expect_manual_row_approx(sr, "\\(3 vs 1\\)\\s+", c(0.0226503, 0.0183692), tol = 0.005)

  sc <- manual_section(res, "EX3_CONTRAST", "EX3_POST")
  expect_manual_row_approx(sc, "^\\s*Air\\s+Air\\s+", c(2, 15.45, 0.0004), tol = 0.6)
  expect_manual_row_approx(sc, "^\\s*Air\\s+Train\\s+", c(2, 6.49, 0.0390), tol = 0.3)
  expect_manual_row_approx(sc, "^\\s*Car\\s+Car\\s+", c(2, 11.85, 0.0027), tol = 0.6)
  expect_manual_output_match(sc, "r\\(L\\)\\[32,48\\]")

  sp <- manual_section(res, "EX3_POST", "EX3_OUTC_AIR")
  expect_manual_row_approx(sp, "^\\s*Air#Air#1\\s+", c(0.2713238, 0.0427612), tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*Air#Train#3\\s+", c(0.2990802, 0.0292282), tol = 0.01)
  expect_manual_num_approx(sp, "T1_CHI2", 6.49, tol = 0.3)
  expect_manual_num_approx(sp, "T1_P", 0.0390, tol = 0.02)

  so <- manual_section(res, "EX3_OUTC_AIR", "EX3_OUTC_ALL")
  expect_manual_row_approx(so, "\\(Train vs Air\\)\\s+\\(2 vs 1\\)\\s+", c(1, 1.01, 0.3157), tol = 0.1)
  expect_manual_row_approx(so, "\\(Train vs Air\\)\\s+\\(3 vs 1\\)\\s+", c(1, 1.87, 0.1711), tol = 0.1)
  expect_manual_row_approx(so, "Joint\\s+", c(2, 14.12, 0.0009), tol = 0.6)

  soa <- manual_section(res, "EX3_OUTC_ALL", "EX4_PLOT")
  expect_manual_row_approx(soa, "\\(Train vs Air\\)\\s+\\(joint\\)\\s+Air\\s+", c(2, 14.12, 0.0009), tol = 0.6)
  expect_manual_num_approx(soa, "T2_CHI2", 14.12, tol = 0.6)
  expect_manual_num_approx(soa, "T2_P", 0.0009, tol = 0.005)

  spl <- manual_section(res, "EX4_PLOT")
  expect_manual_row_approx(spl, "^\\s*Air#\\s*1\\s+", c(0.1721153, 0.0456076), tol = 0.01)
  expect_manual_row_approx(spl, "^\\s*Car#16\\s+", c(0.4100206, 0.0758821), tol = 0.01)
  expect_manual_plot_saved(res, "cm_mplot1.svg")
  expect_manual_plot_saved(res, "cm_mplot2.svg")
  expect_manual_plots_distinct(res, c("cm_mplot1.svg", "cm_mplot2.svg"))
})
