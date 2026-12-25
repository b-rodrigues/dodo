# build_stack(duck = TRUE) must reproduce the in-memory stack

test_that("duck build_stack matches in-memory across control types and kappas (medicaid)", {
  skip_if_no_duck()
  data(medicaid)

  grid <- list(
    list(ct = "both", kp = 3L, kq = 2L, nyt = NULL),
    list(ct = "never_treated", kp = 2L, kq = 2L, nyt = NULL),
    list(ct = "not_yet_treated", kp = 1L, kq = 1L, nyt = NULL),
    list(ct = "both", kp = 1L, kq = 1L, nyt = 2L),
    list(ct = "not_yet_treated", kp = 1L, kq = 1L, nyt = 2L)
  )

  for (g in grid) {
    # suppressWarnings: the not_yet_treated configs drop unidentified late
    # cohorts on both paths (warning behavior is tested explicitly below);
    # what matters here is that the two paths produce identical stacks
    mem <- suppressWarnings(
      build_stack(medicaid, "year", "state", "adopt_year",
                  kappa_pre = g$kp, kappa_post = g$kq,
                  control_type = g$ct, nyt_horizon = g$nyt))
    duck <- suppressWarnings(
      build_stack(medicaid, "year", "state", "adopt_year",
                  kappa_pre = g$kp, kappa_post = g$kq,
                  control_type = g$ct, nyt_horizon = g$nyt,
                  duck = TRUE))
    expect_duck_stack_equal(duck, mem, unit_var = "state", time_var = "year")
    expect_equal(duck$n_obs, nrow(mem))
    expect_equal(duck$n_treated, mem[treat == 1, .N])
    duck_disconnect(duck)
  }
})

test_that("duck build_stack matches in-memory on smoke (Date time variables)", {
  skip_if_no_duck()
  data(smoke)

  mem <- build_stack(smoke, "date", "fips", "first_smoke_day",
                     kappa_pre = 2, kappa_post = 4,
                     control_type = "never_treated")
  duck <- build_stack(smoke, "date", "fips", "first_smoke_day",
                      kappa_pre = 2, kappa_post = 4,
                      control_type = "never_treated", duck = TRUE)
  # In-memory normalizes Date -> numeric days; the duck stack must carry the
  # same normalized values
  expect_duck_stack_equal(duck, mem, unit_var = "fips", time_var = "date")
  duck_disconnect(duck)
})

test_that("duck build_stack matches in-memory with survey weights (acs_micro, panel weights)", {
  skip_if_no_duck()
  data(acs_micro)

  mem <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                     kappa_pre = 2, kappa_post = 1, weight_var = "perwt")
  duck <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                      kappa_pre = 2, kappa_post = 1, weight_var = "perwt",
                      duck = TRUE)
  expect_duck_stack_equal(duck, mem, unit_var = "statefip", time_var = "year")
  duck_disconnect(duck)
})

test_that("duck build_stack unsupported combinations error clearly", {
  skip_if_no_duck()
  data(medicaid)
  data(acs_micro)

  expect_error(
    build_stack(acs_micro, "year", "statefip", "adopt_year",
                kappa_pre = 2, kappa_post = 1,
                data_type = "repeated_cross_section", duck = TRUE),
    "repeated_cross_section.*not yet supported"
  )
  expect_error(
    build_stack(medicaid, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "population_between", duck = TRUE),
    "'pop_var' is required"
  )

  # Column conflicts cannot be overwritten in duck mode
  md <- data.table::copy(medicaid)
  md[, treat := 1L]
  expect_error(
    build_stack(md, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2, duck = TRUE),
    "conflicts"
  )

  # Infeasible kappas produce the same error as in-memory
  expect_error(
    build_stack(medicaid, "year", "state", "adopt_year",
                kappa_pre = 50, kappa_post = 50, duck = TRUE),
    "No feasible sub-experiments"
  )
})

test_that("duck build_stack errors when adopt_var varies within unit", {
  skip_if_no_duck()

  dt <- data.table::data.table(
    unit = rep(1:4, each = 4),
    year = rep(2001:2004, 4),
    adopt = c(rep(2002, 4), c(2002, 2003, 2003, 2003), rep(NA, 8)),
    y = rnorm(16)
  )
  expect_error(
    build_stack(dt, "year", "unit", "adopt",
                kappa_pre = 1, kappa_post = 1, duck = TRUE),
    "varies within unit"
  )
})


test_that("duck drops unidentified sub-experiments and matches memory path", {
  skip_if_no_duck()
  dt <- data.table(
    state = rep(c("A", "B", "C", "D"), each = 7),
    year = rep(2010:2016, 4),
    adopt_year = rep(c(2012, 2014, NA, NA), each = 7),
    outcome = rnorm(28)
  )

  expect_warning(
    mem <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       control_type = "not_yet_treated"),
    "unidentified sub-experiment.*2014"
  )
  expect_warning(
    duck <- build_stack(dt, "year", "state", "adopt_year",
                        kappa_pre = 1, kappa_post = 1,
                        control_type = "not_yet_treated", duck = TRUE),
    "unidentified sub-experiment.*2014"
  )
  expect_duck_stack_equal(duck, mem, unit_var = "state", time_var = "year")
  duck_disconnect(duck)

  # all-unidentified errors, as in memory
  dt2 <- dt[state %in% c("A", "B")]
  expect_error(
    build_stack(dt2, "year", "state", "adopt_year",
                kappa_pre = 1, kappa_post = 3,
                control_type = "not_yet_treated", duck = TRUE),
    "No sub-experiment has both treated and control units"
  )
})
