# Backend-equivalence harness
#
# Compares two fitted stacked event-study models (any mix of fixest / lm /
# future duck backends) via their extracted event-time coefficients. Used to
# pin fixest == lm today and duck == in-memory in the duck test files.

expect_stack_models_equal <- function(object, expected,
                                      tolerance = 1e-8,
                                      compare_se = FALSE) {
  c1 <- stack_coefs(object)
  c2 <- stack_coefs(expected)
  data.table::setorder(c1, event_time)
  data.table::setorder(c2, event_time)
  expect_equal(c1$event_time, c2$event_time)
  expect_equal(c1$estimate, c2$estimate, tolerance = tolerance)
  if (compare_se) {
    expect_equal(c1$se, c2$se, tolerance = tolerance)
  }
  avg1 <- attr(object, "avg_post_att")
  avg2 <- attr(expected, "avg_post_att")
  if (!is.null(avg1) && !is.null(avg2)) {
    expect_equal(avg1$estimate, avg2$estimate, tolerance = tolerance)
    if (compare_se) expect_equal(avg1$se, avg2$se, tolerance = tolerance)
  }
  invisible(TRUE)
}

# Run one named scenario (data + build_stack args + outcome) through
# build_stack and return the stack; scenarios are shared between the
# invariant tests and (later) the duck equivalence tests.
backend_scenarios <- function() {
  data(medicaid, envir = environment())
  data(smoke, envir = environment())
  list(
    medicaid_both = list(
      data = medicaid, time_var = "year", unit_var = "state",
      adopt_var = "adopt_year", kappa_pre = 3L, kappa_post = 2L,
      control_type = "both", outcome_var = "uninsured", cluster_var = "state"
    ),
    medicaid_never = list(
      data = medicaid, time_var = "year", unit_var = "state",
      adopt_var = "adopt_year", kappa_pre = 2L, kappa_post = 2L,
      control_type = "never_treated", outcome_var = "uninsured",
      cluster_var = "state"
    ),
    medicaid_nyt = list(
      data = medicaid, time_var = "year", unit_var = "state",
      adopt_var = "adopt_year", kappa_pre = 1L, kappa_post = 1L,
      control_type = "not_yet_treated", outcome_var = "uninsured",
      cluster_var = "state"
    ),
    smoke_never = list(
      data = smoke, time_var = "date", unit_var = "fips",
      adopt_var = "first_smoke_day", kappa_pre = 2L, kappa_post = 4L,
      control_type = "never_treated", outcome_var = "dietal_pm25",
      cluster_var = "fips"
    ),
    smoke_both = list(
      data = smoke, time_var = "date", unit_var = "fips",
      adopt_var = "first_smoke_day", kappa_pre = 2L, kappa_post = 4L,
      control_type = "both", outcome_var = "dietal_pm25",
      cluster_var = "fips"
    )
  )
}

build_scenario_stack <- function(sc) {
  # suppressWarnings: not_yet_treated scenarios drop unidentified late
  # cohorts with a warning (tested explicitly in test-build_stack.R); the
  # scenarios here only need the resulting identified stack
  suppressWarnings(build_stack(
    data = sc$data, time_var = sc$time_var, unit_var = sc$unit_var,
    adopt_var = sc$adopt_var, kappa_pre = sc$kappa_pre,
    kappa_post = sc$kappa_post, control_type = sc$control_type
  ))
}
