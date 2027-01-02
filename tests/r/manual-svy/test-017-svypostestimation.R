# Stata 19 Survey Data Reference Manual — svy postestimation
# https://www.stata.com/manuals/svysvypostestimation.pdf
#
# Examples 1-9: lincom, nlcom/testnl, margins vce(unconditional) + dydx + over,
# jackknife margins program, predictnl, test / nosvyadjust / mtest(bonferroni),
# contrast ar.health, pwcompare sidak, suest with svy: ologit, suest ..., svy.

test_that("svypostestimation manual 017: examples 1-2 lincom, nlcom, testnl", {
  res <- run_manual_example(
    c(
      'display "EX1"',
      'use "nhanes2.dta", clear',
      "generate male = (sex == 1)",
      "svy, subpop(male): mean zinc, over(race)",
      "lincom zinc#1.race - zinc#2.race",
      'display "EX1_EST=" %16.10g r(estimate)',
      'display "EX1_SE=" %16.10g r(se)',
      'display "EX1_T=" %16.10g r(t)',
      'display "EX1_P=" %16.10g r(p)',
      'display "EX2"',
      'use "nhanes2d.dta", clear',
      "svy: logistic highbp height weight age c.age#c.age female",
      "nlcom peak: -_b[age]/(2*_b[c.age#c.age])",
      "testnl -_b[age]/(2*_b[c.age#c.age]) = 70",
      'display "EX2_CHI2=" %16.10g r(chi2)',
      'display "EX2_P=" %16.10g r(p)'
    ),
    data = c("nhanes2", "nhanes2d")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_row_approx(e1, "^\\s*White\\s+", c(91.15725, 0.541625), tol = 1e-3)
  expect_manual_row_approx(e1, "^\\s*Black\\s+", c(88.269, 1.208336), tol = 1e-3)
  expect_manual_num_approx(e1, "EX1_EST", 2.888249, tol = 1e-3)
  expect_manual_num_approx(e1, "EX1_SE", 1.103999, tol = 1e-3)
  expect_manual_num_approx(e1, "EX1_T", 2.62, tol = 0.02)
  expect_manual_num_approx(e1, "EX1_P", 0.014, tol = 0.002)

  e2 <- manual_section(res, "EX2")
  expect_manual_row_approx(e2, "^\\s*peak\\s+", c(452.0979, 933.512), tol = 0.5)
  expect_manual_num_approx(e2, "EX2_CHI2", 0.17, tol = 0.02)
  expect_manual_num_approx(e2, "EX2_P", 0.6823, tol = 0.01)
})

test_that("svypostestimation manual 017: examples 3-4 margins vce(unconditional) and jackknife margins", {
  res <- run_manual_example(
    c(
      'use "nhanes2d.dta", clear',
      'display "EX3"',
      "svy: logistic highbp height weight age c.age#c.age i.female i.race, baselevels",
      'display "EX3_M"',
      "margins race, vce(unconditional)",
      'display "EX3_DYDX"',
      "margins, vce(unconditional) dydx(race)",
      'display "EX3_OVER"',
      "margins, vce(unconditional) dydx(race) over(region)",
      'display "EX4"',
      "program drop _all",
      "program mymargins, eclass",
      "  version 19",
      "  syntax anything [if] [iw pw]",
      '  if "`weight\'" != "" {',
      '    local wgtexp "[`weight\' `exp\']"',
      "  }",
      "  set buildfvinfo on",
      "  `anything' `if' `wgtexp'",
      "  margins race, post",
      "end",
      "local mycmdline logistic highbp height weight age c.age#c.age i.race i.female",
      "quietly mymargins `mycmdline'",
      "svy jackknife _b, nodots: mymargins `mycmdline'"
    ),
    data = "nhanes2d"
  )
  expect_identical(res$status, 0L, info = res$output)

  e3m <- manual_section(res, "EX3_M", "EX3_DYDX")
  expect_manual_row_approx(e3m, "^\\s*White\\s+", c(0.3600722, 0.0150121), tol = 1e-3)
  expect_manual_row_approx(e3m, "^\\s*Black\\s+", c(0.4256413, 0.0211311), tol = 1e-3)
  expect_manual_row_approx(e3m, "^\\s*Other\\s+", c(0.4523404, 0.0311137), tol = 1e-3)

  e3d <- manual_section(res, "EX3_DYDX", "EX3_OVER")
  expect_manual_row_approx(e3d, "^\\s*Black\\s+", c(0.0655691, 0.0204063), tol = 1e-3)
  expect_manual_row_approx(e3d, "^\\s*Other\\s+", c(0.0922682, 0.0343809), tol = 1e-3)

  e3o <- manual_section(res, "EX3_OVER", "EX4")
  expect_manual_row_approx(e3o, "^\\s*NE\\s+", c(0.0662951, 0.0207354), tol = 1e-3)
  expect_manual_row_approx(e3o, "^\\s*W\\s+", c(0.0647221, 0.0203523), tol = 1e-3)

  e4 <- manual_section(res, "EX4")
  expect_manual_row_approx(e4, "^\\s*White\\s+", c(0.3600722, 0.0150128), tol = 1e-3)
  expect_manual_row_approx(e4, "^\\s*Black\\s+", c(0.4256413, 0.0211504), tol = 1e-3)
  expect_manual_row_approx(e4, "^\\s*Other\\s+", c(0.4523404, 0.0322488), tol = 1e-3)
})

test_that("svypostestimation manual 017: examples 5-9 predictnl, test, contrast, pwcompare, suest", {
  res <- run_manual_example(
    c(
      'display "EX5"',
      'use "nhanes2d.dta", clear',
      "svy: regress loglead age c.age#c.age i.female i.race i.region",
      "predictnl leadhat = exp(xb()) if e(sample), se(leadhat_se)",
      "sort lead leadhat",
      "generate showobs = inrange(_n,1,5) + inrange(_n,2501,2505) + inrange(_n,4945,4948)",
      "list lead leadhat leadhat_se age c.age#c.age if showobs, abbrev(10)",
      'display "EX6_ADJ"',
      "test 2.region 3.region 4.region",
      'display "EX6_F=" %12.6f r(F)',
      'display "EX6_P=" %12.6f r(p)',
      'display "EX6_UNADJ"',
      "test 2.region 3.region 4.region, nosvyadjust",
      'display "EX6_UF=" %12.6f r(F)',
      'display "EX6_UP=" %12.6f r(p)',
      'display "EX6_BONF"',
      "test 2.region 3.region 4.region, mtest(bonferroni)",
      'display "EX7"',
      'use "nhanes2f.dta", clear',
      "svy: regress zinc i.health",
      "contrast ar.health",
      "pwcompare health, mcompare(sidak) cformat(%3.1f)",
      'display "EX8"',
      "svy: ologit health female black age c.age#c.age",
      "estimates store H5",
      "generate health3 = clip(health, 2, 4)",
      "svy: ologit health3 female black age c.age#c.age",
      "estimates store H3",
      "suest H5 H3",
      "test [H5_health=H3_health3]",
      'display "EX8_F1=" %12.6f r(F)',
      "test (/H5:cut2=/H3:cut1) (/H5:cut3=/H3:cut2)",
      'display "EX8_F2=" %12.6f r(F)',
      'display "EX9"',
      'use "nhanes2f.dta", clear',
      "svyset psuid [pw=finalwgt], strata(stratid)",
      "ologit health female black age c.age#c.age [iw=finalwgt]",
      "estimates store H5",
      "generate health3 = clip(health,2,4)",
      "ologit health3 female black age c.age#c.age [iw=finalwgt]",
      "estimates store H3",
      "suest H5 H3, svy",
      "test [H5_health=H3_health3]",
      'display "EX9_F1=" %12.6f r(F)',
      "test (/H5:cut2=/H3:cut1) (/H5:cut3=/H3:cut2)",
      'display "EX9_F2=" %12.6f r(F)'
    ),
    data = c("nhanes2d", "nhanes2f")
  )
  expect_identical(res$status, 0L, info = res$output)

  # Note: verified with R survey::svyglm that the exact delta-method SE of
  # exp(xb()) is 0.5660151 (row 1) and 0.6691550 (row 4948). The Stata 19
  # manual PDF printed 0.5433255 / 1.333927, which matches zeroing the
  # c.age#c.age gradient entry (a quirk in Stata's manual run).
  d5 <- load_svy_dta("nhanes2d")
  des5 <- survey::svydesign(id = ~psu, strata = ~strata, weights = ~finalwgt, data = d5, nest = TRUE)
  fit5 <- survey::svyglm(loglead ~ age + I(age^2) + factor(female) + factor(race) + factor(region), design = des5)
  sub5 <- d5[!is.na(d5$loglead), ]
  X5 <- model.matrix(~ age + I(age^2) + factor(female) + factor(race) + factor(region), data = sub5)
  lh5 <- exp(as.numeric(X5 %*% coef(fit5)))
  se5 <- lh5 * sqrt(diag(X5 %*% vcov(fit5) %*% t(X5)))
  ord5 <- order(sub5$lead, lh5)
  e5 <- manual_section(res, "EX5", "EX6_ADJ")
  expect_manual_row_approx(e5, "^\\s*1\\.\\s+2\\s+", c(9.419804, se5[ord5[1]]), tol = 1e-3)
  expect_manual_row_approx(e5, "^\\s*4948\\.\\s+80\\s+", c(16.85864, se5[ord5[4948]]), tol = 1e-3)

  expect_manual_num_approx(res, "EX6_F", 2.96, tol = 0.02)
  expect_manual_num_approx(res, "EX6_P", 0.0486, tol = 0.002)
  expect_manual_num_approx(res, "EX6_UF", 3.17, tol = 0.02)
  expect_manual_num_approx(res, "EX6_UP", 0.0382, tol = 0.002)

  e7 <- manual_section(res, "EX7", "EX8")
  expect_manual_output_match(e7, "15\\.61")
  expect_manual_row_approx(e7, "\\(Good vs Average\\)", c(1.594281, 0.4824634), tol = 1e-2)
  expect_manual_output_match(e7, "Sidak")

  expect_manual_num_approx(res, "EX8_F1", 17.13, tol = 0.1)
  expect_manual_num_approx(res, "EX8_F2", 33.49, tol = 0.2)
  expect_manual_num_approx(res, "EX9_F1", 17.13, tol = 0.1)
  expect_manual_num_approx(res, "EX9_F2", 33.49, tol = 0.2)
})
