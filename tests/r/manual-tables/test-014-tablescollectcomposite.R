# Stata 19 Customizable Tables and Collected Results Reference Manual — collect composite
# https://www.stata.com/manuals/tablescollectcomposite.pdf
#
# Three worked examples are executed below in the same order as the manual.

test_that("collectcomposite: example 1 means and standard deviations", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "table (result[mu_1 mu_2 p]) (command), command(ttest bpsystol, by(sex)) command(ttest tcresult, by(sex))",
      "quietly: table () (command), command(ttest bpsystol, by(sex)) command(ttest tcresult, by(sex)) command(ttest tgresult, by(sex))",
      'collect label levels command 1 "Systolic BP" 2 "Cholesterol (mg/dL)" 3 "Triglycerides (mg/dL)", modify',
      "collect style header result, level(hide)",
      "collect style cell result, nformat(%6.2f)",
      "collect style cell result[p], nformat(%7.3f)",
      "collect layout (command) (result[mu_1 sd_1 mu_2 sd_2 p])",
      "collect composite define msd1 = mu_1 sd_1, delimiter(\u00b1) trim",
      "collect composite define msd2 = mu_2 sd_2, delimiter(\u00b1) trim",
      'collect label levels result msd1 "Males" msd2 "Females" p "p-value", modify',
      "collect style header result, level(label)",
      "collect layout (command) (result[msd1 msd2 p])"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ttest bpsystol, by\\(sex\\)\\s+ttest tcresult, by\\(sex\\)")
  expect_manual_output_match(res, "x1 mean for population 1\\s+132\\.8877\\s+213\\.1731")
  expect_manual_output_match(res, "Systolic BP\\s+132\\.89\\s+20\\.99\\s+129\\.07\\s+25\\.13\\s+0\\.000")
  expect_manual_output_match(res, "Cholesterol \\(mg/dL\\)\\s+213\\.17\\s+45\\.98\\s+221\\.74\\s+51\\.95\\s+0\\.000")
  expect_manual_output_match(res, "Triglycerides \\(mg/dL\\)\\s+154\\.63\\s+112\\.30\\s+133\\.85\\s+77\\.58\\s+0\\.000")
  expect_manual_output_match(res, "Males\\s+Females\\s+p-value")
  expect_manual_output_match(res, "Systolic BP\\s+132\\.89\u00b120\\.99\\s+129\\.07\u00b125\\.13\\s+0\\.000")
  expect_manual_output_match(res, "Cholesterol \\(mg/dL\\)\\s+213\\.17\u00b145\\.98\\s+221\\.74\u00b151\\.95\\s+0\\.000")
  expect_manual_output_match(res, "Triglycerides \\(mg/dL\\)\\s+154\\.63\u00b1112\\.30\\s+133\\.85\u00b177\\.58\\s+0\\.000")
})

test_that("collectcomposite: example 2 means, medians, SDs, and confidence intervals", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "foreach x of varlist bpsystol tcresult tgresult {",
      "    ttest `x', by(sex)",
      "    collect get mymean=r(mu_1) mysd=r(sd_1), tags(var[`x'] sex[1])",
      "    collect get mymean=r(mu_2) mysd=r(sd_2), tags(var[`x'] sex[2])",
      "    forvalues i = 1/2 {",
      "        ci means `x' if sex==`i'",
      "        collect get r(lb) r(ub), tags(var[`x'] sex[`i'])",
      "        summarize `x' if sex==`i', detail",
      "        collect get r(p50), tags(var[`x'] sex[`i'])",
      "    }",
      "}",
      "collect composite define meanci = lb ub, delimiter(-) trim",
      "collect style cell result, nformat(%6.2f) halign(center)",
      'collect style cell result[meanci], sformat("[%s]")',
      "collect composite define meansd = mymean mysd, delimiter(\u00b1) trim",
      'collect style cell result[p50], sformat("(%s)")',
      "collect composite define msdmed = meansd p50",
      "collect style header result, level(hide)",
      "collect layout (var#result[msdmed meanci]) (sex)",
      "collect style cell cell_type[column-header], halign(center)",
      'collect title "Mean, SD, median, and confidence interval values for health measures"',
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean, SD, median, and confidence interval values for health measures")
  expect_manual_output_match(res, "Male\\s+Female")
  expect_manual_output_match(res, "Systolic blood pressure\\s+132\\.89\u00b120\\.99 \\(130\\.00\\)\\s+129\\.07\u00b125\\.13 \\(124\\.00\\)")
  expect_manual_output_match(res, "\\[132\\.30-133\\.47\\]\\s+\\[128\\.40-129\\.74\\]")
  expect_manual_output_match(res, "Serum cholesterol \\(mg/dL\\)\\s+213\\.17\u00b145\\.98 \\(209\\.00\\)\\s+221\\.74\u00b151\\.95 \\(217\\.00\\)")
  expect_manual_output_match(res, "\\[211\\.89-214\\.46\\]\\s+\\[220\\.35-223\\.12\\]")
  expect_manual_output_match(res, "Serum triglycerides \\(mg/dL\\)\\s+154\\.63\u00b1112\\.30 \\(128\\.00\\)\\s+133\\.85\u00b177\\.58 \\(115\\.00\\)")
  expect_manual_output_match(res, "\\[150\\.17-159\\.09\\]\\s+\\[130\\.87-136\\.83\\]")
})

test_that("collectcomposite: example 3 regression results", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "collect create regress",
      "quietly: collect: regress bpsystol i.agegrp bmi i.sex",
      "collect style cell result[_r_b _r_p], nformat(%5.2f) halign(center)",
      'collect style cell result[_r_ci], nformat(%9.2f) sformat("[%s]") cidelimiter(,)',
      "collect composite define coefci = _r_b _r_ci, trim",
      "collect layout (colname) (result[coefci _r_p])",
      "collect composite define myci = _r_lb _r_ub, delimiter(,)",
      'collect style cell result[myci], nformat(%9.2f) sformat("[%s]")',
      "collect composite define coefci2 = _r_b myci, trim override",
      'collect label levels result coefci2 "Coef. [__LEVEL__% CI]"',
      "collect layout (colname) (result[coefci2 _r_p])",
      "quietly: collect: regress bpsystol i.agegrp bmi i.sex i.race",
      "collect layout (colname) (cmdset#result[coefci2 _r_p])",
      "collect style showbase off",
      "collect style column, dups(center)",
      'collect label levels cmdset 1 "Model 1" 2 "Model 2"',
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: regress")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+0\\.87\\s+\\[-0\\.37,\\s*2\\.10\\]\\s+0\\.17")
  expect_manual_output_match(res, "70\\+\\s+28\\.00\\s+\\[26\\.55,\\s*29\\.45\\]\\s+0\\.00")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.36\\s+\\[1\\.28,\\s*1\\.44\\]\\s+0\\.00")
  expect_manual_output_match(res, "Female\\s+-4\\.07\\s+\\[-4\\.82,\\s*-3\\.32\\]\\s+0\\.00")
  expect_manual_output_match(res, "Coef\\. \\[95% CI\\]")
  expect_manual_output_match(res, "Model 1\\s+Model 2")
  expect_manual_output_match(res, "Black\\s+2\\.61\\s+\\[1\\.39,\\s*3\\.84\\]\\s+0\\.00")
  expect_manual_output_match(res, "Other\\s+2\\.07\\s+\\[-0\\.65,\\s*4\\.78\\]\\s+0\\.14")
})

test_that("collectcomposite: R oracle verifies the ttest group means and standard deviations", {
  d <- manual_read_df("nhanes2l")
  for (v in c("bpsystol", "tcresult", "tgresult")) {
    m1 <- mean(d[[v]][d$sex == 1], na.rm = TRUE)
    m2 <- mean(d[[v]][d$sex == 2], na.rm = TRUE)
    s1 <- sd(d[[v]][d$sex == 1], na.rm = TRUE)
    s2 <- sd(d[[v]][d$sex == 2], na.rm = TRUE)
    if (v == "bpsystol") {
      expect_equal(c(m1, s1, m2, s2), c(132.89, 20.99, 129.07, 25.13), tolerance = 5e-3)
    } else if (v == "tcresult") {
      expect_equal(c(m1, s1, m2, s2), c(213.17, 45.98, 221.74, 51.95), tolerance = 5e-3)
    } else {
      expect_equal(c(m1, s1, m2, s2), c(154.63, 112.30, 133.85, 77.58), tolerance = 5e-3)
    }
  }
})

test_that("collectcomposite: R oracle verifies example 3 regression results", {
  d <- manual_read_df("nhanes2l")
  fit1 <- summary(lm(bpsystol ~ factor(agegrp) + bmi + factor(sex), data = d))
  expect_equal(unname(fit1$coefficients[c("bmi", "(Intercept)"), 1]),
               c(1.36, 87.08), tolerance = 5e-3)
  expect_equal(unname(fit1$coefficients[c("factor(sex)2", "(Intercept)"), 1]),
               c(-4.07, 87.08), tolerance = 5e-3)
  expect_equal(unname(fit1$coefficients[c("factor(agegrp)2", "factor(agegrp)6"), 1]),
               c(0.87, 28.00), tolerance = 5e-3)
})
