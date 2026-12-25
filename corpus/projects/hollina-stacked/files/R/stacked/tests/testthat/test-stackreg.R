# Tests for stackreg()

test_that("stackreg validates inputs", {
  # Data without required columns
  bad_data <- data.table::data.table(
    x = 1:10,
    y = rnorm(10)
  )

  expect_error(stackreg(bad_data, "y"), "does not contain 'q_weight'")
})

test_that("stackreg returns model object", {
  skip_if_not_installed("fixest")

  # Create test data
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model <- stackreg(stack, "outcome")

  expect_true(inherits(model, "fixest"))
})

test_that("stackreg handles clustering", {
  skip_if_not_installed("fixest")

  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Without clustering
  model_no_cluster <- stackreg(stack, "outcome")

  # With clustering
  model_cluster <- stackreg(stack, "outcome", cluster_var = "state")

  # Both should work
  expect_true(inherits(model_no_cluster, "fixest"))
  expect_true(inherits(model_cluster, "fixest"))
})

test_that("stackreg validates reference period", {
  skip_if_not_installed("fixest")

  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Invalid reference period should error
  expect_error(stackreg(stack, "outcome", ref_period = -10),
               "Reference period .* not found")
})

test_that("stackreg computes average post-period ATT", {
  skip_if_not_installed("fixest")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model <- stackreg(stack, "outcome", cluster_var = "state")

  # Check that avg_post_att attribute exists
  avg_att <- attr(model, "avg_post_att")
  expect_true(!is.null(avg_att))
  expect_true(is.list(avg_att))

  # Check structure
  expect_true("estimate" %in% names(avg_att))
  expect_true("se" %in% names(avg_att))
  expect_true("ci_lower" %in% names(avg_att))
  expect_true("ci_upper" %in% names(avg_att))
  expect_true("n_periods" %in% names(avg_att))

  # Check values are reasonable
  expect_true(is.numeric(avg_att$estimate))
  expect_true(is.numeric(avg_att$se))
  expect_true(avg_att$se > 0)  # SE should be positive
  expect_true(avg_att$ci_lower < avg_att$estimate)
  expect_true(avg_att$ci_upper > avg_att$estimate)
  expect_equal(avg_att$n_periods, 3L)  # event_time 0, 1, 2
})
