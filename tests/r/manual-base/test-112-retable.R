# Stata 19 Base Reference Manual — etable
# https://www.stata.com/manuals/retable.pdf
#
# Worked examples on nhanes2l.dta:
#   quietly: regress bpsystol age weight i.region
#   etable
#   etable, title(Model for systolic blood pressure) showstars showstarsnote
#   quietly: regress bpsystol i.sex weight; estimates store model1
#   quietly: regress bpsystol i.sex i.agegrp weight; estimates store model2
#   etable, estimates(model1 model2) mstat(N) mstat(r2_a)
#   mvreg bpsystol bpdiast = age weight
#   etable, showeq column(index)

test_that("etable: manual worked examples for single and multiple models", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "quietly: regress bpsystol age weight i.region",
      "etable",
      "etable, title(Model for systolic blood pressure) showstars showstarsnote",
      "quietly: regress bpsystol i.sex weight",
      "estimates store model1",
      "quietly: regress bpsystol i.sex i.agegrp weight",
      "estimates store model2",
      "etable, estimates(model1 model2) mstat(N) mstat(r2_a)",
      'etable, estimates(model1 model2) mstat(N) mstat(r2_a) column(index) showstars showstarsnote cstat(_r_b) title("Models for systolic blood pressure") cstat(_r_ci, nformat(%6.1f) cidelimiter(","))'
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # First example: default table with coefficient and standard error per row.
  expect_manual_output_match(res, "bpsystol")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407")
  expect_manual_output_match(res, "Region")
  expect_manual_output_match(res, "MW\\s+-0\\.240")
  expect_manual_output_match(res, "S\\s+-0\\.619")
  expect_manual_output_match(res, "W\\s+-0\\.862")
  expect_manual_output_match(res, "Intercept\\s+71\\.708")
  expect_manual_output_match(res, "Number of observations\\s+10351")

  # Title and significance stars example.
  expect_manual_output_match(res, "^Model for systolic blood pressure\\s*$")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638 \\*\\*")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407 \\*\\*")
  expect_manual_output_match(res, "Intercept\\s+71\\.708 \\*\\*")
  expect_manual_output_match(res, "\\*\\* p<\\.01, \\* p<\\.05")

  # Two stored models with N and adjusted R-squared.
  expect_manual_output_match(res, "Sex")
  expect_manual_output_match(res, "Female\\s+1\\.420\\s+1\\.041")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.452\\s+0\\.436")
  expect_manual_output_match(res, "Age group")
  expect_manual_output_match(res, "Intercept\\s+97\\.634\\s+86\\.710")
  expect_manual_output_match(res, "Number of observations\\s+10351\\s+10351")
  expect_manual_output_match(res, "Adjusted R-squared\\s+0\\.08\\s+0\\.30")

  # Column index, stars, title, and confidence intervals.
  expect_manual_output_match(res, "^Models for systolic blood pressure\\s*$")
  expect_manual_output_match(res, "1\\s+2")
  expect_manual_output_match(res, "Female\\s+1\\.420 \\*\\*\\s+1\\.041 \\*")
  expect_manual_output_match(res, "\\[0\\.5,\\s+2\\.4\\]\\s+\\[0\\.2,\\s+1\\.9\\]")
  expect_manual_output_match(res, "Intercept\\s+97\\.634 \\*\\*\\s+86\\.710 \\*\\*")
})

test_that("etable: manual multiple-equation example with showeq", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "mvreg bpsystol bpdiast = age weight",
      "etable, showeq column(index)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Systolic blood pressure")
  expect_manual_output_match(res, "Diastolic blood pressure")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.188")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.312")
  expect_manual_output_match(res, "Intercept\\s+71\\.271")
  expect_manual_output_match(res, "Intercept\\s+50\\.376")
  expect_manual_output_match(res, "Number of observations\\s+10351")
})

test_that("etable: R oracle reproduces the nhanes2l regression coefficients", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  d$region <- factor(as.integer(d$region), levels = 1:4)
  d$sex <- factor(as.integer(d$sex))
  d$agegrp <- factor(as.integer(d$agegrp))

  fit1 <- lm(bpsystol ~ age + weight + region, data = d)
  b1 <- coef(fit1)
  expect_equal(unname(b1[c("(Intercept)", "age", "weight")]),
               c(71.708, 0.638, 0.407), tolerance = 5e-4)
  expect_equal(unname(b1[grep("^region", names(b1))]),
               c(-0.240, -0.619, -0.862), tolerance = 5e-4)
  expect_equal(nobs(fit1), 10351)

  fit_m1 <- lm(bpsystol ~ sex + weight, data = d)
  fit_m2 <- lm(bpsystol ~ sex + agegrp + weight, data = d)
  expect_equal(unname(coef(fit_m1)[c("(Intercept)", "weight")]),
               c(97.634, 0.452), tolerance = 5e-4)
  expect_equal(unname(coef(fit_m2)[c("(Intercept)", "weight")]),
               c(86.710, 0.436), tolerance = 5e-4)
  expect_equal(summary(fit_m1)$adj.r.squared, 0.08, tolerance = 5e-3)
  expect_equal(summary(fit_m2)$adj.r.squared, 0.30, tolerance = 5e-3)

  fit_sys <- lm(bpsystol ~ age + weight, data = d)
  fit_dia <- lm(bpdiast ~ age + weight, data = d)
  expect_equal(unname(coef(fit_sys)),
               c(71.271, 0.638, 0.407), tolerance = 5e-4)
  expect_equal(unname(coef(fit_dia)),
               c(50.376, 0.188, 0.312), tolerance = 5e-4)
})
