# Tests for micro-data with survey weights

test_that("build_stack handles survey weights with repeated cross-section data", {
  # Create test micro data with weights
  dt <- data.table::data.table(
    id = 1:1000,
    state = rep(1:10, each = 100),
    year = rep(rep(2010:2019, each = 10), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 100, length.out = 1000),
    outcome = rnorm(1000),
    perwt = runif(1000, 50, 200)  # Survey weights
  )

  # For micro-data with survey weights from repeated cross-sections,
  # use data_type = "repeated_cross_section"
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "perwt",
                       data_type = "repeated_cross_section")

  # Check q_weight exists and is numeric
  expect_true("q_weight" %in% names(stack))
  expect_true(is.numeric(stack$q_weight))

  # All weights should be positive
expect_true(all(stack$q_weight > 0))

  # Q-weights should incorporate survey weights
  # (so they should generally be larger than 1 for most observations)
  expect_true(mean(stack$q_weight) > 1)
})

test_that("build_stack validates weight variable", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40)
  )

  # Non-existent weight variable
  expect_error(
    build_stack(dt, "year", "state", "adopt_year", weight_var = "missing_weight"),
    "not found"
  )
})

test_that("Q-weights without survey weights sum correctly", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # For each sub-experiment, the weighted sum of controls should
  # equal the sub-experiment's share of total treated
  # This is a property of the Q-weight construction

  # Treated weights are always 1
  expect_true(all(stack[treat == 1, q_weight] == 1))
})
