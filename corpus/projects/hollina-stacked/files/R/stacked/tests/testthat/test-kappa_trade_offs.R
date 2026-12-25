# Tests for kappa_trade_offs()

test_that("kappa_trade_offs returns correct structure", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 15),
    year = rep(2005:2019, 10),
    adopt_year = rep(c(2010, 2012, NA, NA, 2010), each = 15, length.out = 150),
    outcome = rnorm(150)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 0:2,
                             kappa_post_range = 0:2)

  # Check structure - new column names
  expect_true(inherits(result, "data.table"))
  expect_true("kappa_pre" %in% names(result))
  expect_true("kappa_post" %in% names(result))
  expect_true("n_sub_exp" %in% names(result))
  expect_true("n_event_times" %in% names(result))
  expect_true("n_obs" %in% names(result))
  expect_true("total_treated_obs" %in% names(result))
  expect_true("total_control_obs" %in% names(result))
  expect_true("avg_treated_per_period" %in% names(result))
  expect_true("avg_control_per_period" %in% names(result))
  expect_true("sd_treated_per_period" %in% names(result))
  expect_true("sd_control_per_period" %in% names(result))
  expect_true("adoption_times_str" %in% names(result))

  # Old columns should NOT be present
  expect_false("n_treated" %in% names(result))
  expect_false("n_control" %in% names(result))

  # Should have 3 x 3 = 9 rows
  expect_equal(nrow(result), 9)
})

test_that("kappa_trade_offs shows fewer sub-experiments with larger kappa", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 15),
    year = rep(2005:2019, 10),
    adopt_year = rep(c(2008, 2010, 2012, 2014, NA), each = 15, length.out = 150),
    outcome = rnorm(150)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 0:5,
                             kappa_post_range = 0:5)

  # Larger kappa should have fewer or equal sub-experiments
  result_small <- result[kappa_pre == 1 & kappa_post == 1]
  result_large <- result[kappa_pre == 4 & kappa_post == 4]

  expect_true(result_small$n_sub_exp >= result_large$n_sub_exp)
})

test_that("kappa_trade_offs validates inputs", {
  dt <- data.table::data.table(
    state = 1:10,
    year = 2010:2019,
    adopt_year = c(2015, NA, NA, NA, NA, NA, NA, NA, NA, NA)
  )

  expect_error(kappa_trade_offs(dt, "year", "state", "missing_col"),
               "not found in data")
})

test_that("n_event_times equals kappa_pre + kappa_post + 1", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 15),
    year = rep(2005:2019, 10),
    adopt_year = rep(c(2010, 2012, NA, NA, 2010), each = 15, length.out = 150),
    outcome = rnorm(150)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 0:4,
                             kappa_post_range = 0:4)

  # Check relationship for all rows
  for (i in seq_len(nrow(result))) {
    expected_n_event_times <- result$kappa_pre[i] + result$kappa_post[i] + 1
    expect_equal(result$n_event_times[i], expected_n_event_times,
                 info = sprintf("Row %d: kappa_pre=%d, kappa_post=%d",
                                i, result$kappa_pre[i], result$kappa_post[i]))
  }
})

test_that("n_obs equals total_treated_obs + total_control_obs", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 15),
    year = rep(2005:2019, 10),
    adopt_year = rep(c(2010, 2012, NA, NA, 2010), each = 15, length.out = 150),
    outcome = rnorm(150)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 0:3,
                             kappa_post_range = 0:3)

  # Check relationship for rows with data
  for (i in seq_len(nrow(result))) {
    if (result$n_obs[i] > 0) {
      expect_equal(result$n_obs[i],
                   result$total_treated_obs[i] + result$total_control_obs[i],
                   info = sprintf("Row %d: n_obs=%d, total_treated=%d, total_control=%d",
                                  i, result$n_obs[i],
                                  result$total_treated_obs[i],
                                  result$total_control_obs[i]))
    }
  }
})

test_that("kappa_trade_offs matches build_stack output exactly", {
  data(medicaid, package = "stacked")

  # Test multiple kappa combinations
  for (kp in 1:3) {
    for (kq in 1:3) {
      tradeoffs <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                     kappa_pre_range = kp, kappa_post_range = kq,
                                     control_type = "both")
      stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = kp, kappa_post = kq,
                           control_type = "both")

      row <- tradeoffs[kappa_pre == kp & kappa_post == kq]

      # Verify n_obs
      expect_equal(row$n_obs, nrow(stack),
                   info = sprintf("n_obs mismatch for kappa_pre=%d, kappa_post=%d", kp, kq))

      # Verify total treated observations
      expect_equal(row$total_treated_obs, sum(stack$treat == 1),
                   info = sprintf("total_treated mismatch for kappa_pre=%d, kappa_post=%d", kp, kq))

      # Verify total control observations
      expect_equal(row$total_control_obs, sum(stack$treat == 0),
                   info = sprintf("total_control mismatch for kappa_pre=%d, kappa_post=%d", kp, kq))

      # Verify per-period averages match actual
      actual_by_event <- stack[, .(n_treat = sum(treat == 1),
                                   n_ctrl = sum(treat == 0)), by = event_time]
      expect_equal(row$avg_treated_per_period, round(mean(actual_by_event$n_treat), 2),
                   tolerance = 0.01,
                   info = sprintf("avg_treated mismatch for kappa_pre=%d, kappa_post=%d", kp, kq))
      expect_equal(row$avg_control_per_period, round(mean(actual_by_event$n_ctrl), 2),
                   tolerance = 0.01,
                   info = sprintf("avg_control mismatch for kappa_pre=%d, kappa_post=%d", kp, kq))
    }
  }
})

test_that("kappa_trade_offs matches build_stack for all control_types", {
  data(medicaid, package = "stacked")

  for (ctrl_type in c("both", "never_treated", "not_yet_treated")) {
    tradeoffs <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                   kappa_pre_range = 3, kappa_post_range = 2,
                                   control_type = ctrl_type)
    stack <- suppressWarnings(
      build_stack(medicaid, "year", "state", "adopt_year",
                  kappa_pre = 3, kappa_post = 2,
                  control_type = ctrl_type))

    row <- tradeoffs[kappa_pre == 3 & kappa_post == 2]

    expect_equal(row$n_obs, nrow(stack),
                 info = sprintf("n_obs mismatch for control_type=%s", ctrl_type))
    expect_equal(row$total_treated_obs, sum(stack$treat == 1),
                 info = sprintf("total_treated mismatch for control_type=%s", ctrl_type))
    expect_equal(row$total_control_obs, sum(stack$treat == 0),
                 info = sprintf("total_control mismatch for control_type=%s", ctrl_type))
  }
})

test_that("control_type affects control counts appropriately", {
  data(medicaid, package = "stacked")

  tradeoffs_both <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                      kappa_pre_range = 3, kappa_post_range = 2,
                                      control_type = "both")
  tradeoffs_never <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                       kappa_pre_range = 3, kappa_post_range = 2,
                                       control_type = "never_treated")
  tradeoffs_notyet <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                        kappa_pre_range = 3, kappa_post_range = 2,
                                        control_type = "not_yet_treated")

  row_both <- tradeoffs_both[kappa_pre == 3 & kappa_post == 2]
  row_never <- tradeoffs_never[kappa_pre == 3 & kappa_post == 2]
  row_notyet <- tradeoffs_notyet[kappa_pre == 3 & kappa_post == 2]

  # "both" should have >= controls than either "never_treated" or "not_yet_treated" alone
  expect_true(row_both$total_control_obs >= row_never$total_control_obs)
  expect_true(row_both$total_control_obs >= row_notyet$total_control_obs)

  # Treated counts agree where every cohort is identified (never-treated
  # controls exist for all cohorts in medicaid)
  expect_equal(row_both$total_treated_obs, row_never$total_treated_obs)

  # Under not_yet_treated, the latest cohorts have no later adopters to serve
  # as controls; those unidentified cohorts are excluded (as in build_stack),
  # so the treated count is smaller and n_unidentified_sub_exp accounts for
  # the excluded cohorts
  expect_true(row_notyet$total_treated_obs <= row_both$total_treated_obs)
  expect_true(row_notyet$n_unidentified_sub_exp >= 1L)
  expect_equal(row_notyet$n_sub_exp + row_notyet$n_unidentified_sub_exp,
               row_both$n_sub_exp)
})

test_that("balanced panels have zero sd for per-period counts", {
  # Create a perfectly balanced panel
  dt <- data.table::data.table(
    state = rep(1:20, each = 15),
    year = rep(2005:2019, 20),
    adopt_year = rep(c(2010, 2012, 2014, NA), each = 15, length.out = 300),
    outcome = rnorm(300)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 2, kappa_post_range = 2)

  row <- result[kappa_pre == 2 & kappa_post == 2]

  # For balanced panels, sd should be 0
  expect_equal(row$sd_treated_per_period, 0)
  expect_equal(row$sd_control_per_period, 0)
})

test_that("zero feasible returns all zeros with correct structure", {
  # Create data where large kappa makes all adoption times infeasible
  dt <- data.table::data.table(
    state = rep(1:5, each = 5),
    year = rep(2010:2014, 5),
    adopt_year = rep(2012, 25),  # Only one adoption time
    outcome = rnorm(25)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 5, kappa_post_range = 5)

  # kappa_pre=5, kappa_post=5 requires 2012-5=2007 to 2012+5=2017

  # but data only has 2010-2014, so no feasible sub-experiments
  row <- result[kappa_pre == 5 & kappa_post == 5]

  expect_equal(row$n_sub_exp, 0)
  expect_equal(row$n_obs, 0)
  expect_equal(row$total_treated_obs, 0)
  expect_equal(row$total_control_obs, 0)
  expect_equal(row$avg_treated_per_period, 0)
  expect_equal(row$avg_control_per_period, 0)
  expect_equal(row$sd_treated_per_period, 0)
  expect_equal(row$sd_control_per_period, 0)
  expect_equal(row$adoption_times_str, "")
  # n_event_times should still be computed
  expect_equal(row$n_event_times, 5 + 5 + 1)
})

test_that("kappa_trade_offs with nyt_horizon matches build_stack", {
  data(medicaid, package = "stacked")

  for (ctrl_type in c("both", "not_yet_treated")) {
    for (h in c(1, 3, 5)) {
      tradeoffs <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                     kappa_pre_range = 3, kappa_post_range = 2,
                                     control_type = ctrl_type,
                                     nyt_horizon = h)
      stack <- suppressWarnings(
        build_stack(medicaid, "year", "state", "adopt_year",
                    kappa_pre = 3, kappa_post = 2,
                    control_type = ctrl_type,
                    nyt_horizon = h))

      row <- tradeoffs[kappa_pre == 3 & kappa_post == 2]

      expect_equal(row$n_obs, nrow(stack),
                   info = sprintf("n_obs mismatch: control_type=%s, nyt_horizon=%d",
                                  ctrl_type, h))
      expect_equal(row$total_treated_obs, sum(stack$treat == 1),
                   info = sprintf("treated mismatch: control_type=%s, nyt_horizon=%d",
                                  ctrl_type, h))
      expect_equal(row$total_control_obs, sum(stack$treat == 0),
                   info = sprintf("control mismatch: control_type=%s, nyt_horizon=%d",
                                  ctrl_type, h))
    }
  }
})

test_that("nyt_horizon reduces controls in kappa_trade_offs", {
  data(medicaid, package = "stacked")

  tradeoffs_none <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                      kappa_pre_range = 3, kappa_post_range = 2,
                                      control_type = "not_yet_treated")
  tradeoffs_h2 <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                                    kappa_pre_range = 3, kappa_post_range = 2,
                                    control_type = "not_yet_treated",
                                    nyt_horizon = 2)

  row_none <- tradeoffs_none[kappa_pre == 3 & kappa_post == 2]
  row_h2 <- tradeoffs_h2[kappa_pre == 3 & kappa_post == 2]

  # With nyt_horizon, should have fewer or equal controls
  expect_true(row_h2$total_control_obs <= row_none$total_control_obs)
})

test_that("single event-time has zero sd", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 15),
    year = rep(2005:2019, 10),
    adopt_year = rep(c(2010, NA), each = 15, length.out = 150),
    outcome = rnorm(150)
  )

  result <- kappa_trade_offs(dt, "year", "state", "adopt_year",
                             kappa_pre_range = 0, kappa_post_range = 0)

  row <- result[kappa_pre == 0 & kappa_post == 0]

  # Single event-time (just t=0), sd should be 0
  expect_equal(row$n_event_times, 1)
  expect_equal(row$sd_treated_per_period, 0)
  expect_equal(row$sd_control_per_period, 0)
})
