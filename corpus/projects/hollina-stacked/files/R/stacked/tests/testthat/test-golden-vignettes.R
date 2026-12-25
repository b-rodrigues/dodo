# Golden regression tests
#
# These pin the numerical results shown in the rendered vignettes so that any
# refactor (or alternative backend, e.g. duck = TRUE) that changes results is
# caught immediately. Values were computed from the package at the commit that
# matches the published vignettes and cross-checked against docs/articles.
#
# Estimates use tolerance 1e-6 (cross-platform BLAS wiggle); counts are exact.

test_that("golden: medicaid stack dimensions and kappa table (introduction vignette)", {
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 3, kappa_post = 2)
  expect_identical(nrow(stack), 600L)
  expect_identical(stack[treat == 1, .N], 210L)
  expect_identical(stack[treat == 0, .N], 390L)

  kt <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                         kappa_pre_range = 1:4, kappa_post_range = 1:4)
  row <- kt[kappa_pre == 3 & kappa_post == 2]
  expect_identical(row$n_sub_exp, 4L)
  expect_identical(row$n_event_times, 6L)
  expect_identical(row$n_obs, 600L)
  expect_identical(row$total_treated_obs, 210L)
  expect_identical(row$total_control_obs, 390L)
  expect_equal(row$avg_treated_per_period, 35)
  expect_equal(row$avg_control_per_period, 65)
  expect_equal(row$sd_treated_per_period, 0)
  expect_equal(row$sd_control_per_period, 0)
  expect_identical(row$adoption_times_str, "2014, 2015, 2016, 2019")
})

test_that("golden: medicaid avg post ATT (introduction vignette)", {
  skip_if_not_installed("fixest")
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 3, kappa_post = 2)
  model <- stackreg(stack, "uninsured", cluster_var = "state")
  att <- attr(model, "avg_post_att")
  expect_equal(att$estimate, -0.02187775233, tolerance = 1e-6)
  expect_equal(att$se, 0.005628133308, tolerance = 1e-6)
})

test_that("golden: smoke weighted DiD estimates (applied-example vignette)", {
  skip_if_not_installed("fixest")
  data(smoke)

  # Never-treated controls
  s_never <- build_stack(smoke, "date", "fips", "first_smoke_day",
                         kappa_pre = 2, kappa_post = 4,
                         control_type = "never_treated")
  expect_identical(nrow(s_never), 1421L)
  b_never <- fixest::feols(
    dietal_pm25 ~ treat:post | fips^sub_exp + date^sub_exp,
    data = s_never, weights = ~q_weight, cluster = ~fips
  )
  expect_equal(unname(coef(b_never)[1]), 1.704733575, tolerance = 1e-6)
  expect_equal(unname(fixest::se(b_never)[1]), 0.1082881071, tolerance = 1e-6)

  # Both controls
  s_both <- build_stack(smoke, "date", "fips", "first_smoke_day",
                        kappa_pre = 2, kappa_post = 4,
                        control_type = "both")
  expect_identical(nrow(s_both), 2471L)
  b_both <- fixest::feols(
    dietal_pm25 ~ treat:post | fips^sub_exp + date^sub_exp,
    data = s_both, weights = ~q_weight, cluster = ~fips
  )
  expect_equal(unname(coef(b_both)[1]), 1.345834966, tolerance = 1e-6)
  expect_equal(unname(fixest::se(b_both)[1]), 0.1649361785, tolerance = 1e-6)
})

test_that("golden: smoke cohort-aggregation identity (applied-example vignette)", {
  skip_if_not_installed("fixest")
  data(smoke)

  # With never-treated controls, the Q-weighted pooled estimate equals the
  # cohort-size-weighted average of cohort-specific estimates exactly.
  s <- build_stack(smoke, "date", "fips", "first_smoke_day",
                   kappa_pre = 2, kappa_post = 4,
                   control_type = "never_treated")
  pooled <- fixest::feols(
    dietal_pm25 ~ treat:post | fips^sub_exp + date^sub_exp,
    data = s, weights = ~q_weight, cluster = ~fips
  )
  tg1 <- fixest::feols(
    dietal_pm25 ~ treat:post | fips^sub_exp + date^sub_exp,
    data = s[first_smoke_day == as.Date("2016-01-20") | is.na(first_smoke_day)],
    cluster = ~fips
  )
  tg2 <- fixest::feols(
    dietal_pm25 ~ treat:post | fips^sub_exp + date^sub_exp,
    data = s[first_smoke_day == as.Date("2016-02-19") | is.na(first_smoke_day)],
    cluster = ~fips
  )
  n1 <- length(unique(s[first_smoke_day == as.Date("2016-01-20"), fips]))
  n2 <- length(unique(s[first_smoke_day == as.Date("2016-02-19"), fips]))
  aggregate <- (n1 * coef(tg1)[1] + n2 * coef(tg2)[1]) / (n1 + n2)
  expect_equal(unname(aggregate), unname(coef(pooled)[1]), tolerance = 1e-10)
})

test_that("golden: acs_micro repeated cross-section estimates (rcs vignette)", {
  skip_if_not_installed("fixest")
  data(acs_micro)

  r_unw <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                       kappa_pre = 3, kappa_post = 2,
                       data_type = "repeated_cross_section")
  expect_identical(nrow(r_unw), 61254L)
  att_unw <- attr(stackreg(r_unw, "uninsured", cluster_var = "statefip"),
                  "avg_post_att")
  expect_equal(att_unw$estimate, -0.02626785393, tolerance = 1e-6)
  expect_equal(att_unw$se, 0.01431837312, tolerance = 1e-6)

  r_w <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                     kappa_pre = 3, kappa_post = 2,
                     weight_var = "perwt",
                     data_type = "repeated_cross_section")
  att_w <- attr(stackreg(r_w, "uninsured", cluster_var = "statefip"),
                "avg_post_att")
  expect_equal(att_w$estimate, -0.04355665954, tolerance = 1e-6)
  expect_equal(att_w$se, 0.01874450721, tolerance = 1e-6)
})

test_that("golden: propensity-score weights (pscore vignette)", {
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  set.seed(123)
  stack[, x_sim := rnorm(.N)]
  fit <- glm(treat ~ x_sim, family = binomial, data = stack)
  stack[, phat := predict(fit, type = "response")]
  stack <- stack[phat > 0.01 & phat < 0.99]
  stack <- add_pscore_weights(stack, pscore_var = "phat")

  expect_identical(nrow(stack), 500L)
  expect_equal(sum(stack$q_weight_ps), 350.0096432, tolerance = 1e-6)
})
