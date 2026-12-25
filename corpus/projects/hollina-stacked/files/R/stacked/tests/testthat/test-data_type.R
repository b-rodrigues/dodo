# Tests for data_type parameter in build_stack()

# ============================================================================
# Validation tests
# ============================================================================

test_that("build_stack validates data_type parameter", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  # Invalid data_type values - match.arg validates these
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "invalid"),
    "should be one of"
  )

  # Non-character data_type
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = 123),
    "must be NULL or a character vector"
  )
})

test_that("build_stack accepts valid data_type values", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  # Panel should work
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "panel")
  )

  # Repeated cross-section should work
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "repeated_cross_section")
  )
})


# ============================================================================
# Equivalence tests for balanced panel data
# ============================================================================

test_that("data_type values produce identical Q-weights for balanced panel", {
  # For a balanced panel where the same units appear at each time point,

  # both data_type values should produce identical Q-weights because
  # composition is constant within sub-experiments

  set.seed(123)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack_panel <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 2, kappa_post = 2,
                              data_type = "panel")

  stack_rcs <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           data_type = "repeated_cross_section")

  # Merge to compare q_weights
  data.table::setkey(stack_panel, state, year, sub_exp)
  data.table::setkey(stack_rcs, state, year, sub_exp)

  # Q-weights should be identical for balanced panel data
  expect_equal(stack_panel$q_weight, stack_rcs$q_weight, tolerance = 1e-10)
})


# ============================================================================
# Panel with weight_var: no event-time adjustment
# ============================================================================

test_that("panel with weight_var does not apply event-time adjustment", {
  # Key test: a state-year panel with population weights should NOT get
  # event-time adjustment. All treated observations should have q_weight = 1
  # multiplied by their weight (or just the base q-weight pattern).

  set.seed(456)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    pop_weight = rep(runif(10, 1000, 5000), each = 10)  # State populations
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "pop_weight",
                       data_type = "panel")

  # For panel data, treated units should have weights proportional to
  # their survey weight (not varying by event-time within sub-experiment)
  # Let's check that within each sub-exp, treated units with the same
  # state have the same q_weight (up to their pop_weight)

  # Group by sub_exp and state for treated units
  treated <- stack[treat == 1]

  # Within each sub_exp x state combination, all q_weights should be equal
  # because there's no event-time adjustment
  treated_var <- treated[, .(weight_var = var(q_weight)), by = .(sub_exp, state)]

  # Variance should be 0 within each sub_exp x state combination
  expect_true(all(treated_var$weight_var < 1e-10))
})


# ============================================================================
# RCS applies event-time adjustment to both treated AND control
# ============================================================================

test_that("repeated_cross_section applies event-time adjustment", {
  # For repeated cross-section data, both treated and control should have
  # event-time level denominators in the Q-weight formula

  set.seed(789)

  # Create unbalanced micro data where different observations appear at each time
  # This simulates repeated cross-section survey data
  dt_list <- lapply(2010:2019, function(yr) {
    n <- sample(80:120, 1)
    data.table::data.table(
      id = paste0(yr, "_", 1:n),  # Different sample size each year
      year = yr,
      state = sample(1:10, n, replace = TRUE),
      adopt_year = NA_integer_,  # Will set below
      perwt = runif(n, 50, 200)
    )
  })
  dt <- data.table::rbindlist(dt_list)

  # Assign adoption years based on state
  dt[state %in% c(1, 2), adopt_year := 2015L]
  dt[state %in% c(3, 4), adopt_year := 2016L]
  # States 5-10 are never-treated (NA)

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "perwt",
                       data_type = "repeated_cross_section")

  # For RCS data, the Q-weights should vary by event_time within sub-exp
  # because different observations are sampled at each time point

  # Check that q_weights are not constant within sub_exp
  # (they should vary by event_time due to the adjustment)
  weight_variation <- stack[, .(weight_sd = sd(q_weight)), by = sub_exp]
  expect_true(all(weight_variation$weight_sd > 0))
})


# ============================================================================
# Difference test: unbalanced data should differ between data_type values
# ============================================================================

test_that("data_type values produce different Q-weights for unbalanced micro data", {
  # For unbalanced micro data with varying sample sizes across time periods,
  # the two data_type values should produce different Q-weights

  set.seed(101112)

  # Create intentionally unbalanced micro data
  dt_list <- lapply(2010:2019, function(yr) {
    # Vary sample size significantly by year
    n_obs <- if (yr < 2015) 50 else 150

    data.table::data.table(
      id = paste0(yr, "_", 1:n_obs),
      year = yr,
      state = sample(1:10, n_obs, replace = TRUE),
      adopt_year = NA_integer_,
      perwt = runif(n_obs, 50, 200)
    )
  })
  dt <- data.table::rbindlist(dt_list)

  # Assign adoption years
  dt[state %in% c(1, 2, 3), adopt_year := 2015L]
  dt[state %in% c(4, 5), adopt_year := 2016L]

  stack_panel <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 2, kappa_post = 2,
                              weight_var = "perwt",
                              data_type = "panel")

  stack_rcs <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_var = "perwt",
                           data_type = "repeated_cross_section")

  # Sort both for comparison
  data.table::setkey(stack_panel, id, sub_exp)
  data.table::setkey(stack_rcs, id, sub_exp)

  # Q-weights should differ for unbalanced data
  # (the event-time adjustment in RCS should produce different results)
  expect_false(isTRUE(all.equal(stack_panel$q_weight, stack_rcs$q_weight)))
})


# ============================================================================
# Default behavior: panel is the default
# ============================================================================

test_that("data_type defaults to panel", {
  set.seed(131415)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  # Without specifying data_type
  stack_default <- build_stack(dt, "year", "state", "adopt_year",
                                kappa_pre = 2, kappa_post = 2)

  # Explicitly specifying panel
  stack_panel <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 2, kappa_post = 2,
                              data_type = "panel")

  # Should be identical
  data.table::setkey(stack_default, state, year, sub_exp)
  data.table::setkey(stack_panel, state, year, sub_exp)

  expect_equal(stack_default$q_weight, stack_panel$q_weight)
})


# ============================================================================
# Treated units have q_weight = 1 in panel mode without survey weights
# ============================================================================

test_that("treated units have q_weight = 1 in panel mode without survey weights", {
  set.seed(161718)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       data_type = "panel")

  # All treated units should have q_weight = 1
  expect_true(all(stack[treat == 1, q_weight] == 1))
})


# ============================================================================
# Weight types work with both data_type values
# ============================================================================

test_that("all weight_type options work with data_type = panel", {
  set.seed(192021)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500, 4000, 2500, 3500, 1200, 2800),
                     each = 10)
  )

  # ATT (default)
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "panel",
                weight_type = "att")
  )

  # Population between
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "panel",
                weight_type = "population_between",
                pop_var = "population")
  )

  # Population between and within
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "panel",
                weight_type = "pop_constant",
                pop_var = "population")
  )

  # Sample share
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                data_type = "panel",
                weight_type = "sample_share")
  )
})

test_that("all weight_type options work with data_type = repeated_cross_section", {
  set.seed(222324)
  dt <- data.table::data.table(
    id = 1:1000,
    state = rep(1:10, each = 100),
    year = rep(rep(2010:2019, each = 10), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 100, length.out = 1000),
    outcome = rnorm(1000),
    perwt = runif(1000, 50, 200),
    population = rep(c(1000, 5000, 2000, 3000, 1500, 4000, 2500, 3500, 1200, 2800),
                     each = 100)
  )

  # ATT (default) with survey weights
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_var = "perwt",
                data_type = "repeated_cross_section",
                weight_type = "att")
  )

  # Sample share with survey weights
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_var = "perwt",
                data_type = "repeated_cross_section",
                weight_type = "sample_share")
  )
})
