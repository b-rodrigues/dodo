# Stata 19 Extended Regression Models Reference Manual — Intro 9
# https://www.stata.com/manuals/ermintro9.pdf
#
# Full conceptual worked example on wellness.dta:
# - regress true & base
# - eregress endog, entrt, endsel + estimates table
# - eprobit lost4 ... vce(robust)
# - estat teffects (pomean, default, atet)
# - margins r(0 1).wellpgm (if wellpgm, Betty, Fred, noesample), i(0 1).wellpgm
# - margins r.wellpgm, contrast(effects nowald) over(agegrp gymgrp wtgrp sex)
# - predict te, te + table (agegrp gymgrp) (sex wtgrp), statistic(mean te) nformat(%4.2f) nototals

test_that("ERM manual 002 intro9: wellness eregress progression matches manual", {
  res <- run_manual_example(
    c(
      'use "wellness.dta", clear',
      "regress weightloss0 age i.sex weight i.wellpgm health",
      "estimates store true",
      "regress weightloss age i.sex weight i.wellpgm",
      "estimates store base",
      "eregress weightloss age i.sex i.wellpgm, endogenous(weight = i.sex gym)",
      "estimates store endog",
      'display "TBL1_BEGIN"',
      "estimates table true base endog, stats(N) equations(1) keep(#1:)",
      "eregress weightloss age i.sex, endogenous(weight = i.sex gym) entreat(wellpgm = age i.smoke, nointeract)",
      "estimates store entrt",
      'display "TBL2_BEGIN"',
      "estimates table true base endog entrt, stats(N) equations(1) keep(#1:)",
      'display "ENDSEL_BEGIN"',
      "eregress weightloss age i.sex, endogenous(weight = i.sex gym) entreat(wellpgm = age i.smoke, nointeract) select(completed = i.wellpgm experience i.salaried)",
      "estimates store endsel",
      'display "TBL3_BEGIN"',
      "estimates table true base endog entrt endsel, stats(N) equations(1) keep(#1:)"
    ),
    data = "wellness"
  )

  expect_identical(res$status, 0L, info = res$output)

  endsel <- manual_section(res, "ENDSEL_BEGIN", "TBL3_BEGIN")
  expect_manual_output_match(endsel, "Extended linear regression\\s+Number of obs\\s*=\\s*545")
  expect_manual_output_match(endsel, "Selected\\s*=\\s*337")
  expect_manual_output_match(endsel, "Nonselected\\s*=\\s*208")
  expect_manual_row_approx(endsel, "Wald chi2\\(4\\)\\s*=", 749.04, tol = 0.5, label = "endsel Wald chi2")
  expect_manual_row_approx(endsel, "Log likelihood\\s*=", -2800.8318, tol = 0.05, label = "endsel ll")
  expect_manual_row_approx(endsel, "^\\s*age\\s+", c(-0.1114998, 0.0083531), tol = 1e-3, label = "endsel age")
  expect_manual_row_approx(endsel, "^\\s*Male\\s+", c(-1.560765, 0.2062746), tol = 1e-3, label = "endsel sex")
  expect_manual_row_approx(endsel, "^\\s*weight\\s+", c(0.14354, 0.0175073), tol = 1e-3, label = "endsel weight")
  expect_manual_row_approx(endsel, "^\\s*Yes\\s+", c(0.9246275, 0.2750269), tol = 1e-3, occurrence = 1L, label = "endsel wellpgm")
  expect_manual_row_approx(endsel, "^\\s*_cons\\s+", c(-3.679888, 1.464123), tol = 5e-3, occurrence = 1L, label = "endsel _cons")
  expect_manual_row_approx(endsel, "var\\(e\\.weig~s\\)|var\\(e\\.weightloss\\)", c(2.015328, 0.263477), tol = 5e-3, label = "var weightloss")
  expect_manual_row_approx(endsel, "var\\(e\\.weight\\)", c(65.98395, 3.997213), tol = 0.05, label = "var weight")
  expect_manual_row_approx(endsel, "e\\.weightloss\\)", c(0.5434105, 0.0824836), tol = 2e-3, occurrence = 1L, label = "corr completed, weightloss")
  expect_manual_row_approx(endsel, "e\\.weightloss\\)", c(0.5878321, 0.1054098), tol = 2e-3, occurrence = 2L, label = "corr wellpgm, weightloss")
  expect_manual_row_approx(endsel, "e\\.weightloss\\)", c(-0.4801763, 0.089175), tol = 2e-3, occurrence = 3L, label = "corr weight, weightloss")

  tbl3 <- manual_section(res, "TBL3_BEGIN")
  expect_manual_output_match(tbl3, "true\\s+base\\s+endog\\s+entrt\\s+endsel")
  expect_manual_row_approx(tbl3, "^\\s*age\\s+", c(-0.09916437, -0.08009282, -0.07964086, -0.10430319, -0.11149981), tol = 1e-3, label = "tbl3 age")
  expect_manual_row_approx(tbl3, "^\\s*N\\s+", c(545, 337, 337, 337, 545), tol = 0, label = "tbl3 N")
})

test_that("ERM manual 002 intro9: wellness eprobit, estat teffects, margins, and table match manual", {
  res <- run_manual_example(
    c(
      'use "wellness.dta", clear',
      'display "EP_BEGIN"',
      "eprobit lost4 age i.sex, endogenous(weight = i.sex gym) entreat(wellpgm = age i.smoke, nointeract) select(completed = i.wellpgm experience i.salaried) vce(robust)",
      'display "POM_BEGIN"',
      "estat teffects, pomean",
      'display "ATE_BEGIN"',
      "estat teffects",
      'display "ATET_BEGIN"',
      "estat teffects, atet",
      'display "M_ATET_BEGIN"',
      "margins r(0 1).wellpgm if wellpgm, contrast(effects nowald)",
      'display "M_BETTY_BEGIN"',
      'margins r(0 1).wellpgm if name=="Betty", contrast(effects nowald) noesample',
      'display "M_FRED_BEGIN"',
      'margins r(0 1).wellpgm if name=="Fred", contrast(effects nowald) noesample',
      'display "M_FRED_PO_BEGIN"',
      'margins i(0 1).wellpgm if name=="Fred", noesample',
      'display "M_OVER_BEGIN"',
      "margins r.wellpgm, contrast(effects nowald) over(agegrp gymgrp wtgrp sex)",
      'display "TBL_TE_BEGIN"',
      "predict te, te",
      "table (agegrp gymgrp) (sex wtgrp), statistic(mean te) nformat(%4.2f) nototals"
    ),
    data = "wellness"
  )

  expect_identical(res$status, 0L, info = res$output)

  ep <- manual_section(res, "EP_BEGIN", "POM_BEGIN")
  expect_manual_output_match(ep, "Extended probit regression\\s+Number of obs\\s*=\\s*545")
  expect_manual_output_match(ep, "Selected\\s*=\\s*337")
  expect_manual_output_match(ep, "Nonselected\\s*=\\s*208")
  expect_manual_row_approx(ep, "Wald chi2\\(4\\)\\s*=", 184.27, tol = 0.5, label = "eprobit Wald chi2")
  expect_manual_row_approx(ep, "Log pseudolikelihood\\s*=", -2392.5364, tol = 0.05, label = "eprobit ll")
  expect_manual_row_approx(ep, "^\\s*age\\s+", c(-0.0461113, 0.0129744), tol = 1e-3, occurrence = 1L, label = "lost4 age")
  expect_manual_row_approx(ep, "^\\s*Male\\s+", c(-1.192968, 0.1806428), tol = 2e-3, occurrence = 1L, label = "lost4 sex")
  expect_manual_row_approx(ep, "^\\s*weight\\s+", c(0.1131467, 0.0108868), tol = 1e-3, occurrence = 1L, label = "lost4 weight")
  expect_manual_row_approx(ep, "^\\s*Yes\\s+", c(1.370215, 0.4048158), tol = 2e-3, occurrence = 1L, label = "lost4 wellpgm")
  expect_manual_row_approx(ep, "^\\s*_cons\\s+", c(-8.034426, 1.199574), tol = 5e-3, occurrence = 1L, label = "lost4 _cons")
  expect_manual_row_approx(ep, "e\\.lost4\\)", c(0.5236573, 0.1297834), tol = 3e-3, occurrence = 1L, label = "corr completed, lost4")
  expect_manual_row_approx(ep, "e\\.lost4\\)", c(0.249717, 0.2438804), tol = 5e-3, occurrence = 2L, label = "corr wellpgm, lost4")
  expect_manual_row_approx(ep, "e\\.lost4\\)", c(-0.6846067, 0.096236), tol = 3e-3, occurrence = 3L, label = "corr weight, lost4")

  pom <- manual_section(res, "POM_BEGIN", "ATE_BEGIN")
  expect_manual_output_match(pom, "POmean")
  expect_manual_row_approx(pom, "^\\s*No\\s+", c(0.0844851, 0.0431001), tol = 2e-3, label = "POmean No")
  expect_manual_row_approx(pom, "^\\s*Yes\\s+", c(0.4702298, 0.086969), tol = 2e-3, label = "POmean Yes")

  ate <- manual_section(res, "ATE_BEGIN", "ATET_BEGIN")
  expect_manual_output_match(ate, "ATE")
  expect_manual_row_approx(ate, "\\(Yes vs No\\)", c(0.3857447, 0.1226037), tol = 2e-3, label = "ATE")

  atet <- manual_section(res, "ATET_BEGIN", "M_ATET_BEGIN")
  expect_manual_output_match(atet, "Subpop\\. no\\. obs\\s*=\\s*208")
  expect_manual_row_approx(atet, "\\(Yes vs No\\)", c(0.5335926, 0.1098873), tol = 2e-3, label = "ATET")

  m_atet <- manual_section(res, "M_ATET_BEGIN", "M_BETTY_BEGIN")
  expect_manual_row_approx(m_atet, "\\(Yes vs No\\)", c(0.5335926, 0.109483), tol = 2e-3, label = "margins ATET")

  m_betty <- manual_section(res, "M_BETTY_BEGIN", "M_FRED_BEGIN")
  expect_manual_output_match(m_betty, "Number of obs\\s*=\\s*1")
  expect_manual_row_approx(m_betty, "\\(Yes vs No\\)", c(0.5894013, 0.222732), tol = 3e-3, label = "Betty")

  m_fred <- manual_section(res, "M_FRED_BEGIN", "M_FRED_PO_BEGIN")
  expect_manual_row_approx(m_fred, "\\(Yes vs No\\)", c(0.0147468, 0.0226186), tol = 2e-3, label = "Fred contrast")

  m_fred_po <- manual_section(res, "M_FRED_PO_BEGIN", "M_OVER_BEGIN")
  expect_manual_row_approx(m_fred_po, "^\\s*No\\s+", c(0.0000218, 0.0000382), tol = 2e-4, label = "Fred PO No")
  expect_manual_row_approx(m_fred_po, "^\\s*Yes\\s+", c(0.0147686, 0.022641), tol = 2e-3, label = "Fred PO Yes")

  m_over <- manual_section(res, "M_OVER_BEGIN", "TBL_TE_BEGIN")
  expect_manual_row_approx(m_over, "20[-–]29\\s+0\\s+60[-–]69\\s+Female\\s+", c(0.6437056, 0.1621665), tol = 3e-3, label = "over Female 20-29 0 60-69")

  tbl_te <- manual_section(res, "TBL_TE_BEGIN")
  expect_manual_output_match(tbl_te, "0\\.64")
  expect_manual_output_match(tbl_te, "0\\.40")
})
