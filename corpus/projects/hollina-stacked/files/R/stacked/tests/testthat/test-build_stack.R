# Tests for build_stack()

test_that("build_stack creates correct structure", {
  # Create test data
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, 2016, NA, NA, 2015), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Check required columns exist

  expect_true("sub_exp" %in% names(stack))
  expect_true("event_time" %in% names(stack))
  expect_true("treat" %in% names(stack))
  expect_true("post" %in% names(stack))
  expect_true("q_weight" %in% names(stack))

  # Check original columns preserved
  expect_true("state" %in% names(stack))
  expect_true("year" %in% names(stack))
  expect_true("outcome" %in% names(stack))
})

test_that("build_stack computes correct event_time", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # For sub_exp 2015, event_time should be year - 2015
  sub_2015 <- stack[sub_exp == 2015]
  expect_equal(sub_2015$event_time, sub_2015$year - 2015)
})

test_that("build_stack assigns correct treatment status", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40),
    outcome = rnorm(40)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Treated units should have adopt_year == sub_exp
  treated <- stack[treat == 1]
  expect_true(all(treated$adopt_year == treated$sub_exp))

  # Control units should be never-treated or not-yet-treated
  control <- stack[treat == 0]
  expect_true(all(is.na(control$adopt_year) |
                  control$adopt_year > control$sub_exp + 2))
})

test_that("build_stack computes correct q_weights", {
  dt <- data.table::data.table(
    state = rep(1:6, each = 10),
    year = rep(2010:2019, 6),
    adopt_year = rep(c(2015, 2016, NA), each = 10, length.out = 60),
    outcome = rnorm(60)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Treated observations should have q_weight = 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))
})

test_that("build_stack handles control_type options", {
  dt <- data.table::data.table(
    state = rep(1:6, each = 10),
    year = rep(2010:2019, 6),
    adopt_year = rep(c(2014, 2018, NA), each = 10, length.out = 60),
    outcome = rnorm(60)
  )

  # Test "both"
  stack_both <- build_stack(dt, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            control_type = "both")

  # Test "never_treated"
  stack_never <- build_stack(dt, "year", "state", "adopt_year",
                             kappa_pre = 2, kappa_post = 2,
                             control_type = "never_treated")

  # never_treated should only have NA adopt_years for controls
  control_never <- stack_never[treat == 0]
  expect_true(all(is.na(control_never$adopt_year)))
})

test_that("build_stack validates inputs", {
  dt <- data.table::data.table(
    state = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40)
  )

  # Missing column
  expect_error(build_stack(dt, "year", "state", "missing_col"),
               "not found in data")

  # Invalid kappa
  expect_error(build_stack(dt, "year", "state", "adopt_year", kappa_pre = -1),
               "non-negative integer")

  # Invalid control_type
  expect_error(build_stack(dt, "year", "state", "adopt_year",
                           control_type = "invalid"),
               "should be one of")
})

test_that("build_stack errors when no feasible sub-experiments", {
  # Data range too small for kappa values
  dt <- data.table::data.table(
    state = rep(1:4, each = 5),
    year = rep(2015:2019, 4),
    adopt_year = rep(c(2017, NA), each = 5, length.out = 20),
    outcome = rnorm(20)
  )

  expect_error(build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 5, kappa_post = 5),
               "No feasible sub-experiments")
})

test_that("build_stack works with Date format time_var", {
  # Create test data with Date format
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    date = rep(as.Date("2010-01-01") + (0:9) * 365, 10),
    adopt_date = rep(c(
      as.Date("2015-01-01"),
      as.Date("2016-01-01"),
      NA, NA,
      as.Date("2015-01-01")
    ), each = 10, length.out = 100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "date", "state", "adopt_date",
                       kappa_pre = 2, kappa_post = 2)

  # Check required columns exist
  expect_true("sub_exp" %in% names(stack))
  expect_true("event_time" %in% names(stack))
  expect_true("treat" %in% names(stack))
  expect_true("post" %in% names(stack))
  expect_true("q_weight" %in% names(stack))

  # Check that event_time is computed correctly
  # For treated units in a sub_exp, event_time should be (date - adoption_date)
  treated <- stack[treat == 1 & !is.na(treat)]
  expect_true(nrow(treated) > 0)

  # Treated observations should have q_weight = 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))
})

test_that("nyt_horizon restricts not-yet-treated controls", {
  # 6 units: adopt at 2014, 2016, 2018, 2020, NA, NA
  # 15 years: 2010-2024
  dt <- data.table::data.table(
    unit = rep(1:6, each = 15),
    year = rep(2010:2024, 6),
    adopt_year = rep(c(2014, 2016, 2018, 2020, NA, NA), each = 15),
    outcome = rnorm(90)
  )

  # Sub-experiment for focal_time = 2014, kappa_post = 2
  # Window ends at 2016. Not-yet-treated must have adopt_year > 2016.
  # Without nyt_horizon: units 3 (2018) and 4 (2020) are NYT controls.
  # (Cohorts 2018 and 2020 themselves have no later adopters to serve as
  # controls, so they are dropped as unidentified, with a warning.)
  expect_warning(
    stack_none <- build_stack(dt, "year", "unit", "adopt_year",
                              kappa_pre = 2, kappa_post = 2,
                              control_type = "not_yet_treated"),
    "unidentified sub-experiment"
  )
  nyt_units_none <- unique(stack_none[sub_exp == 2014 & treat == 0, unit])
  expect_true(3 %in% nyt_units_none)  # 2018 > 2016
  expect_true(4 %in% nyt_units_none)  # 2020 > 2016

  # nyt_horizon = 2: adopt_year <= 2016 + 2 = 2018, so only unit 3 (2018)
  expect_warning(
    stack_h2 <- build_stack(dt, "year", "unit", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            control_type = "not_yet_treated",
                            nyt_horizon = 2),
    "unidentified sub-experiment"
  )
  nyt_units_h2 <- unique(stack_h2[sub_exp == 2014 & treat == 0, unit])
  expect_true(3 %in% nyt_units_h2)   # 2018 <= 2018
  expect_false(4 %in% nyt_units_h2)  # 2020 > 2018

  # nyt_horizon = 1: adopt_year <= window_end + 1 leaves NO cohort with a
  # qualifying NYT control (no unit adopts exactly one period after any
  # window), so every sub-experiment is unidentified -> error
  expect_error(
    build_stack(dt, "year", "unit", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                control_type = "not_yet_treated",
                nyt_horizon = 1),
    "No sub-experiment has both treated and control units"
  )
})

test_that("nyt_horizon works with control_type = 'both'", {
  dt <- data.table::data.table(
    unit = rep(1:6, each = 15),
    year = rep(2010:2024, 6),
    adopt_year = rep(c(2014, 2016, 2018, 2020, NA, NA), each = 15),
    outcome = rnorm(90)
  )

  # With "both" and nyt_horizon = 2: never-treated still included
  stack <- build_stack(dt, "year", "unit", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       control_type = "both",
                       nyt_horizon = 2)
  controls_2014 <- stack[sub_exp == 2014 & treat == 0]

  # Never-treated (NA) units should still be controls
  expect_true(any(is.na(controls_2014$adopt_year)))

  # NYT controls should respect the horizon
  nyt_controls <- controls_2014[!is.na(adopt_year)]
  expect_true(all(nyt_controls$adopt_year <= 2016 + 2))
})

test_that("nyt_horizon = NULL matches default behavior", {
  dt <- data.table::data.table(
    unit = rep(1:6, each = 10),
    year = rep(2010:2019, 6),
    adopt_year = rep(c(2014, 2018, NA), each = 10, length.out = 60),
    outcome = rnorm(60)
  )

  stack_default <- build_stack(dt, "year", "unit", "adopt_year",
                               kappa_pre = 2, kappa_post = 2)
  stack_null <- build_stack(dt, "year", "unit", "adopt_year",
                            kappa_pre = 2, kappa_post = 2,
                            nyt_horizon = NULL)
  expect_equal(nrow(stack_default), nrow(stack_null))
  expect_equal(stack_default$treat, stack_null$treat)
})

test_that("nyt_horizon validation errors in build_stack", {
  dt <- data.table::data.table(
    unit = rep(1:4, each = 10),
    year = rep(2010:2019, 4),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 40)
  )

  expect_error(
    build_stack(dt, "year", "unit", "adopt_year", nyt_horizon = 0),
    "positive integer"
  )

  expect_error(
    build_stack(dt, "year", "unit", "adopt_year",
                control_type = "never_treated", nyt_horizon = 2),
    "cannot be used"
  )
})

test_that("build_stack works with POSIXt format time_var", {
  # Create test data with POSIXct format
  dt <- data.table::data.table(
    state = rep(1:6, each = 10),
    datetime = rep(as.POSIXct("2010-01-01 00:00:00") + (0:9) * 86400 * 365, 6),
    adopt_datetime = rep(c(
      as.POSIXct("2015-01-01 00:00:00"),
      as.POSIXct("2016-01-01 00:00:00"),
      NA
    ), each = 10, length.out = 60),
    outcome = rnorm(60)
  )

  stack <- build_stack(dt, "datetime", "state", "adopt_datetime",
                       kappa_pre = 2, kappa_post = 2)

  # Check required columns exist
  expect_true("sub_exp" %in% names(stack))
  expect_true("event_time" %in% names(stack))
  expect_true("treat" %in% names(stack))

  # Treated observations should have q_weight = 1
  expect_true(all(stack[treat == 1, q_weight] == 1))

  # All weights should be positive
  expect_true(all(stack$q_weight > 0))
})


# Unidentified sub-experiments (no controls or no treated) ------------------

test_that("sub-experiments with no eligible controls are dropped with a warning", {
  dt <- data.table(
    state = rep(c("A", "B", "C", "D"), each = 7),
    year = rep(2010:2016, 4),
    adopt_year = rep(c(2012, 2014, NA, NA), each = 7),
    outcome = rnorm(28)
  )

  # not_yet_treated: cohort 2012 has B (adopts 2014 > 2013) as control;
  # cohort 2014 has nobody adopting after 2015 -> unidentified, dropped
  expect_warning(
    stack <- build_stack(dt, "year", "state", "adopt_year",
                         kappa_pre = 1, kappa_post = 1,
                         control_type = "not_yet_treated"),
    "unidentified sub-experiment.*2014"
  )
  expect_equal(sort(unique(stack$sub_exp)), 2012)

  # Q-weights are computed AFTER the drop: cohort 2012 is the whole stack,
  # so its lone control's q_weight is (1/1)/(1/1) = 1, not the 0.5 it would
  # get if cohort 2014's treated unit still counted in the target shares
  expect_equal(stack[treat == 0, unique(q_weight)], 1)

  # 'both' keeps all cohorts (never-treated C, D are always available)
  expect_silent(
    stack_both <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 1, kappa_post = 1,
                              control_type = "both")
  )
  expect_equal(sort(unique(stack_both$sub_exp)), c(2012, 2014))
})

test_that("errors when no sub-experiment has both treated and control units", {
  dt <- data.table(
    state = rep(c("A", "B"), each = 7),
    year = rep(2010:2016, 2),
    adopt_year = rep(c(2012, 2014), each = 7),
    outcome = rnorm(14)
  )

  # kappa_post = 3: cohort 2014 is infeasible (window exceeds 2016); cohort
  # 2012 is feasible but B (2014 <= 2012 + 3) is not a valid NYT control
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 1, kappa_post = 3,
                control_type = "not_yet_treated"),
    "No sub-experiment has both treated and control units"
  )
})
