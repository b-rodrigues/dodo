# Independent R cross-check of the book oracle expected.json files (Python-computed).
# Dodo is NOT involved. Reference is helper-book-oracles.R (float-aware lm).
# Tolerance 1e-6 relative: expected.json used double precision for generated
# variables, while the R reference (like Stata) stores them as float.

bx_cmp_block <- function(got, m, label, tol = 1e-6) {
  for (k in setdiff(names(m), c("coefficients"))) {
    expect_equal(got[[k]], m[[k]], tolerance = tol, info = paste(label, k))
  }
  for (v in names(m$coefficients)) {
    expect_equal(got$coefficients[[v]]$coef, m$coefficients[[v]]$coef, tolerance = tol, info = paste(label, v))
    expect_equal(got$coefficients[[v]]$se, m$coefficients[[v]]$se, tolerance = tol, info = paste(label, v))
    if (!is.null(m$coefficients[[v]]$t)) {
      expect_equal(got$coefficients[[v]]$t, m$coefficients[[v]]$t, tolerance = tol, info = paste(label, v))
    }
  }
}

for (case in c("adkins_hill_ch02_food_regression", "adkins_hill_ch04_log_wage_education",
               "baum_itsp2_housing_regression", "baum_itsp2_quadratic_age",
               "baum_itsp2_deaths_regression")) {
  local({
    case <- case
    test_that(paste("R cross-check:", case), {
      got <- bx_r_blocks(case)
      bx_cmp_block(got[[1]], bx_exp(case)$results, case)
    })
  })
}

for (case in c("adkins_hill_ch04_wheat_yield", "kohler_kreuter_daus4_income_models")) {
  local({
    case <- case
    test_that(paste("R cross-check:", case), {
      got <- bx_r_blocks(case)
      ms <- unname(bx_exp(case)$models)
      for (i in seq_along(ms)) bx_cmp_block(got[[i]], ms[[i]], paste(case, i))
    })
  })
}

test_that("R cross-check: baum_itsp2_union_ttest", {
  d <- bx_data("baum_itsp2_union_ttest", "uniont.dta")
  e <- bx_exp("baum_itsp2_union_ttest")$results
  tt <- t.test(age ~ union, data = d, var.equal = TRUE)
  expect_equal(sum(d$union == 0), e$group0_union0_N)
  expect_equal(sum(d$union == 1), e$group1_union1_N)
  expect_equal(unname(tt$estimate[1]), e$group0_union0_mean, tolerance = 1e-9)
  expect_equal(unname(tt$estimate[2]), e$group1_union1_mean, tolerance = 1e-9)
  expect_equal(unname(tt$statistic), e$t, tolerance = 1e-8)
  expect_equal(unname(tt$parameter), e$df)
  expect_equal(tt$p.value, e$p_two_sided, tolerance = 1e-6)
})

test_that("R cross-check: baum_itsp2_grunfeld_fixed_effects (lm dummies and plm)", {
  d <- bx_data("baum_itsp2_grunfeld_fixed_effects", "grunfeld.dta")
  e <- bx_exp("baum_itsp2_grunfeld_fixed_effects")$results
  fit <- lm(invest ~ mvalue + kstock + factor(company), d)
  cf <- coef(summary(fit))
  expect_equal(nobs(fit), e$N)
  expect_equal(fit$df.residual, e$df_r)  # N - groups - slopes = 188
  expect_equal(length(unique(d$company)), e$groups)
  for (v in names(e$coefficients)) {
    expect_equal(cf[v, "Estimate"], e$coefficients[[v]]$coef, tolerance = 1e-6)
    expect_equal(cf[v, "Std. Error"], e$coefficients[[v]]$se, tolerance = 1e-6)
  }
  skip_if_not_installed("plm")
  pf <- plm::plm(invest ~ mvalue + kstock, data = d, index = c("company", "year"), model = "within")
  pc <- coef(summary(pf))
  for (v in names(e$coefficients)) {
    expect_equal(pc[v, "Estimate"], e$coefficients[[v]]$coef, tolerance = 1e-6)
    expect_equal(pc[v, "Std. Error"], e$coefficients[[v]]$se, tolerance = 1e-6)
  }
})

test_that("R cross-check: long_workflow_ch04_returned_results", {
  d <- bx_data("long_workflow_ch04_returned_results", "wf-lfp.dta")
  e <- bx_exp("long_workflow_ch04_returned_results")$results
  expect_equal(nrow(d), e$N)
  expect_equal(mean(d$age), e$age_mean, tolerance = 1e-9)
  expect_equal(sd(d$age), e$age_sd, tolerance = 1e-9)
  expect_equal(mean(bx_float(d$age - 42.53785)), e[["age_mean_minus_42.53785_mean"]],
               tolerance = 1e-8, scale = 1)
  expect_lt(abs(mean(d$age - mean(d$age)) - e$age_centered_with_r_mean_mean), 1e-12)
})
