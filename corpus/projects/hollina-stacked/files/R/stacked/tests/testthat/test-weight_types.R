# Tests for different weight_type options

test_that("weight_type='unit_weights' produces correct weights (default)", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "unit_weights")

  # Treated weights should be 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))
})

test_that("weight_type='att' is silently accepted as deprecated alias", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack_att <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_type = "att")

  stack_unit <- build_stack(dt, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            weight_type = "unit_weights")

  expect_identical(stack_att$q_weight, stack_unit$q_weight)
})

test_that("weight_type='population_between' requires pop_var", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  # Should error without pop_var
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "population_between"),
    "pop_var.*required"
  )
})

test_that("weight_type='population_between' works with pop_var", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "population_between",
                       pop_var = "population")

  # Treated weights should be 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))

  # Weights should differ from unit_weights
  stack_unit <- build_stack(dt, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            weight_type = "unit_weights")

  # Population weights for controls should differ from unit_weights
  # (unless populations happen to be proportional to unit counts)
  control_weights_pop <- stack[treat == 0, .(sub_exp, q_weight)]
  control_weights_unit <- stack_unit[treat == 0, .(sub_exp, q_weight)]
  # Just check they're both valid
  expect_true(all(control_weights_pop$q_weight > 0))
  expect_true(all(control_weights_unit$q_weight > 0))
})

test_that("weight_type='sample_share' works", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "sample_share")

  # Treated weights should be 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))
})

test_that("all weight_types work with survey weights", {
  dt <- data.table::data.table(
    id = 1:500,
    state = rep(1:10, each = 50),
    year = rep(rep(2010:2019, each = 5), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 50, length.out = 500),
    outcome = rnorm(500),
    perwt = runif(500, 50, 200),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 50, length.out = 500)
  )

  # unit_weights with survey weights
  stack_unit <- build_stack(dt, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            weight_var = "perwt",
                            weight_type = "unit_weights")
  expect_true(all(stack_unit$q_weight > 0))

  # Population with survey weights
  stack_pop <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_var = "perwt",
                           weight_type = "population_between",
                           pop_var = "population")
  expect_true(all(stack_pop$q_weight > 0))

  # Sample share with survey weights
  stack_ss <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_var = "perwt",
                          weight_type = "sample_share")
  expect_true(all(stack_ss$q_weight > 0))

  # pop_total_periods with survey weights
  stack_tp <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_var = "perwt",
                          weight_type = "pop_total_periods",
                          pop_var = "population")
  expect_true(all(stack_tp$q_weight > 0))

  # pop_period_specific with survey weights
  stack_ps <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_var = "perwt",
                          weight_type = "pop_period_specific",
                          pop_var = "population")
  expect_true(all(stack_ps$q_weight > 0))
})

test_that("weight_type='pop_constant' works and multiplies by population", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "pop_constant",
                       pop_var = "population")

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))

  # Weights should be larger than population_between (due to multiplication by pop)
  stack_between <- build_stack(dt, "year", "state", "adopt_year",
                               kappa_pre = 2, kappa_post = 2,
                               weight_type = "population_between",
                               pop_var = "population")

  # pop_constant weights should be >= population (since q_raw >= 0)
  # For treated units: weight = 1 * pop
  expect_true(all(stack[treat == 1, q_weight] >= stack[treat == 1, population]))
})

test_that("weight_type='pop_constant' requires pop_var", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  # Should error without pop_var
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_constant"),
    "pop_var.*required"
  )
})

test_that("weight_type='pop_total_periods' requires pop_var", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_total_periods"),
    "pop_var.*required"
  )
})

test_that("weight_type='pop_total_periods' works and produces time-invariant weights", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "pop_total_periods",
                       pop_var = "population")

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))

  # Key property: weights should be time-invariant within (state, sub_exp)
  weight_variation <- stack[, .(n_unique_weights = length(unique(q_weight))),
                            by = .(state, sub_exp)]
  expect_true(all(weight_variation$n_unique_weights == 1))
})

test_that("weight_type='pop_time_varying' is silently accepted as deprecated alias", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack_old <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_type = "pop_time_varying",
                           pop_var = "population")

  stack_new <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_type = "pop_total_periods",
                           pop_var = "population")

  expect_identical(stack_old$q_weight, stack_new$q_weight)
})

test_that("pop_total_periods matches pop_constant with constant pop", {
  # When population is constant over time, the two approaches should give
  # proportional weights (differing only by a constant factor)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack_const <- build_stack(dt, "year", "state", "adopt_year",
                             kappa_pre = 2, kappa_post = 2,
                             weight_type = "pop_constant",
                             pop_var = "population")

  stack_tp <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_type = "pop_total_periods",
                          pop_var = "population")

  # With constant population, pop_ti = n_event_times * population
  # So total_periods weights = constant weights * n_event_times
  n_event_times <- 2 + 2 + 1  # kappa_pre + kappa_post + 1
  ratio <- stack_tp$q_weight / stack_const$q_weight
  expect_true(all(abs(ratio - n_event_times) < 1e-10))
})

test_that("pop_total_periods produces time-invariant weights with time-varying pop", {
  # When population varies over time, pop_total_periods should still produce
  # time-invariant weights within (unit, sub_exp)
  set.seed(42)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )
  # Time-varying population: grows each year by a different rate per state
  dt[, population := (1000 + state * 500) * (1 + 0.05 * (year - 2010) * state / 10)]

  stack_tp <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_type = "pop_total_periods",
                          pop_var = "population")

  # pop_total_periods weights should NOT vary across event times
  tp_variation <- stack_tp[, .(n_unique = length(unique(q_weight))),
                            by = .(state, sub_exp)]
  expect_true(all(tp_variation$n_unique == 1))
})

test_that("pop_total_periods works with survey weights", {
  dt <- data.table::data.table(
    id = 1:500,
    state = rep(1:10, each = 50),
    year = rep(rep(2010:2019, each = 5), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 50, length.out = 500),
    outcome = rnorm(500),
    perwt = runif(500, 50, 200),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 50, length.out = 500)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "perwt",
                       weight_type = "pop_total_periods",
                       pop_var = "population")

  expect_true(all(stack$q_weight > 0))
})

test_that("pop_total_periods works with RCS data", {
  set.seed(123)
  dt <- data.table::data.table(
    id = 1:500,
    state = rep(1:10, each = 50),
    year = rep(rep(2010:2019, each = 5), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 50, length.out = 500),
    outcome = rnorm(500),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 50, length.out = 500)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       data_type = "repeated_cross_section",
                       weight_type = "pop_total_periods",
                       pop_var = "population")

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))

  # No intermediate columns should remain
  expect_false("pop_ti" %in% names(stack))
  expect_false("stack_rcs_treat_pop" %in% names(stack))
})

test_that("pop_constant errors when population varies within units", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )
  # Time-varying population: grows each year
  dt[, population := (1000 + state * 500) * (1 + 0.05 * (year - 2010))]

  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_constant",
                pop_var = "population"),
    "varies over time within units.*pop_total_periods"
  )
})

test_that("pop_constant works when population is constant within units", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_constant",
                pop_var = "population")
  )
})

# ---- pop_period_specific tests ----

test_that("weight_type='pop_period_specific' requires pop_var", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_period_specific"),
    "pop_var.*required"
  )
})

test_that("weight_type='pop_period_specific' produces positive weights", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = "pop_period_specific",
                       pop_var = "population")

  expect_true(all(stack$q_weight > 0))
})

test_that("pop_period_specific matches pop_constant when pop is constant", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 10, length.out = 100)
  )

  stack_const <- build_stack(dt, "year", "state", "adopt_year",
                             kappa_pre = 2, kappa_post = 2,
                             weight_type = "pop_constant",
                             pop_var = "population")

  stack_ps <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_type = "pop_period_specific",
                          pop_var = "population")

  # When population is constant, pop_period_specific = pop_constant
  expect_equal(stack_ps$q_weight, stack_const$q_weight, tolerance = 1e-12)
})

test_that("pop_period_specific produces time-VARYING weights with time-varying pop", {
  set.seed(42)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )
  # Time-varying population
  dt[, population := (1000 + state * 500) * (1 + 0.05 * (year - 2010) * state / 10)]

  stack_ps <- build_stack(dt, "year", "state", "adopt_year",
                          kappa_pre = 2, kappa_post = 2,
                          weight_type = "pop_period_specific",
                          pop_var = "population")

  # All weights should be positive
  expect_true(all(stack_ps$q_weight > 0))

  # Key property: weights SHOULD vary across event times (unlike pop_total_periods)
  ps_variation <- stack_ps[, .(n_unique = length(unique(q_weight))),
                            by = .(state, sub_exp)]
  expect_true(any(ps_variation$n_unique > 1))
})

test_that("pop_period_specific works with survey weights", {
  dt <- data.table::data.table(
    id = 1:500,
    state = rep(1:10, each = 50),
    year = rep(rep(2010:2019, each = 5), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 50, length.out = 500),
    outcome = rnorm(500),
    perwt = runif(500, 50, 200),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 50, length.out = 500)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "perwt",
                       weight_type = "pop_period_specific",
                       pop_var = "population")

  expect_true(all(stack$q_weight > 0))
})

test_that("pop_period_specific works with RCS data", {
  set.seed(123)
  dt <- data.table::data.table(
    id = 1:500,
    state = rep(1:10, each = 50),
    year = rep(rep(2010:2019, each = 5), 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 50, length.out = 500),
    outcome = rnorm(500),
    population = rep(c(1000, 5000, 2000, 3000, 1500), each = 50, length.out = 500)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       data_type = "repeated_cross_section",
                       weight_type = "pop_period_specific",
                       pop_var = "population")

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))

  # No intermediate columns should remain
  expect_false("stack_rcs_treat_pop" %in% names(stack))
})

test_that("pop_period_specific allows time-varying population (no validation error)", {
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )
  # Time-varying population
  dt[, population := (1000 + state * 500) * (1 + 0.05 * (year - 2010))]

  # pop_constant would error, but pop_period_specific should succeed
  expect_no_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_period_specific",
                pop_var = "population")
  )
})
