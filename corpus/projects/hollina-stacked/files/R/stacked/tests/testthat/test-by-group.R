# Per-timing-group estimation (by_group = TRUE) and its displays

test_that("by-group ATTs reproduce the applied-example cohort goldens and the aggregation identity", {
  skip_if_not_installed("fixest")
  data(smoke)

  stack <- build_stack(smoke, "date", "fips", "first_smoke_day",
                       kappa_pre = 2, kappa_post = 4,
                       control_type = "never_treated")
  gr <- stackreg(stack, "dietal_pm25", cluster_var = "fips",
                 model = "att", fe = "interacted",
                 unit_var = "fips", time_var = "date",
                 by_group = TRUE)

  expect_s3_class(gr, "stackreg_groups")
  expect_identical(nrow(gr$weights), 2L)

  atts <- vapply(gr$models, function(m) attr(m, "avg_post_att")$estimate,
                 numeric(1))
  # cohort-specific estimates from the applied-example vignette
  expect_equal(sort(unname(atts)), c(-0.6800801195, 2.229392588),
               tolerance = 1e-6)

  # the WHF aggregation identity: pooled = sum of weight * cohort ATT
  pooled <- attr(gr$pooled, "avg_post_att")$estimate
  expect_equal(pooled, 1.704733575, tolerance = 1e-6)
  expect_equal(sum(gr$weights$weight * atts), pooled, tolerance = 1e-6)
})

test_that("signflip by-group event study recovers the cohort truths and weights", {
  skip_if_not_installed("fixest")
  data(signflip)

  stack <- build_stack(signflip, "year", "id", "adopt_year",
                       kappa_pre = 2, kappa_post = 1)
  gr <- stackreg(stack, "outcome", cluster_var = "id", by_group = TRUE)

  expect_equal(gr$weights$weight, c(0.2, 0.8), tolerance = 1e-10)
  atts <- vapply(gr$models, function(m) attr(m, "avg_post_att")$estimate,
                 numeric(1))
  expect_equal(unname(atts), c(-20, 8), tolerance = 1e-8)
  expect_equal(attr(gr$pooled, "avg_post_att")$estimate, 2.4,
               tolerance = 1e-8)

  # tidy per-group coefficients carry sub_exp and weight
  cf <- stack_coefs(gr)
  expect_true(all(c("sub_exp", "weight") %in% names(cf)))
  expect_equal(cf[sub_exp == 4 & event_time == 0, estimate], -20,
               tolerance = 1e-8)
  expect_equal(cf[sub_exp == 5 & event_time == 0, estimate], 8,
               tolerance = 1e-8)

  # printing works
  expect_output(print(gr), "weighted sum of cohort ATTs")

  skip_if_not_installed("ggplot2")
  expect_s3_class(stack_plot(gr), "ggplot")
  expect_s3_class(stack_plot(gr, combine = "facet"), "ggplot")
})

test_that("by-group ATT coefplot builds (cohort on x, weight as size)", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")
  data(signflip)

  stack <- build_stack(signflip, "year", "id", "adopt_year",
                       kappa_pre = 2, kappa_post = 1)
  gr <- stackreg(stack, "outcome", cluster_var = "id",
                 model = "att", by_group = TRUE)
  p <- stack_plot(gr)
  expect_s3_class(p, "ggplot")
})

test_that("stack_levels by_group returns per-cohort means with weights", {
  data(signflip)

  stack <- build_stack(signflip, "year", "id", "adopt_year",
                       kappa_pre = 2, kappa_post = 1)
  lv <- stack_levels(stack, "outcome", by_group = TRUE)

  expect_true(all(c("sub_exp", "group_weight", "event_time",
                    "treat_mean", "control_mean") %in% names(lv)))
  # deterministic cohort means: early 10 -> -10, late 5 -> 13
  expect_equal(lv[sub_exp == 4 & event_time == -1, treat_mean], 10)
  expect_equal(lv[sub_exp == 4 & event_time == 0, treat_mean], -10)
  expect_equal(lv[sub_exp == 5 & event_time == -1, treat_mean], 5)
  expect_equal(lv[sub_exp == 5 & event_time == 0, treat_mean], 13)
  expect_equal(unique(lv[, .(sub_exp, group_weight)])$group_weight,
               c(0.2, 0.8), tolerance = 1e-10)

  skip_if_not_installed("ggplot2")
  expect_s3_class(
    stack_plot_levels(stack, "outcome", by_group = TRUE), "ggplot")
  expect_s3_class(
    stack_plot_levels(stack, "outcome", by_group = TRUE,
                      combine = "overlay"), "ggplot")
})

test_that("duck by-group matches in-memory by-group exactly", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2, duck = TRUE)

  gr_mem <- stackreg(mem_stack, "uninsured", cluster_var = "state",
                     by_group = TRUE)
  gr_duck <- stackreg(duck_stack, "uninsured", cluster_var = "state",
                      by_group = TRUE)

  expect_equal(gr_duck$weights$weight, gr_mem$weights$weight,
               tolerance = 1e-10)
  for (g in names(gr_mem$models)) {
    a_m <- attr(gr_mem$models[[g]], "avg_post_att")
    a_d <- attr(gr_duck$models[[g]], "avg_post_att")
    expect_equal(a_d$estimate, a_m$estimate, tolerance = 1e-8, info = g)
    expect_equal(a_d$se, a_m$se, tolerance = 1e-8, info = g)
  }
  a_pm <- attr(gr_mem$pooled, "avg_post_att")
  a_pd <- attr(gr_duck$pooled, "avg_post_att")
  expect_equal(a_pd$estimate, a_pm$estimate, tolerance = 1e-8)
  expect_equal(a_pd$se, a_pm$se, tolerance = 1e-8)

  # duck by-group levels
  lv_mem <- stack_levels(mem_stack, "uninsured", by_group = TRUE)
  lv_duck <- stack_levels(duck_stack, "uninsured", by_group = TRUE)
  expect_equal(as.data.frame(lv_duck), as.data.frame(lv_mem),
               tolerance = 1e-8)

  duck_disconnect(duck_stack)
})
