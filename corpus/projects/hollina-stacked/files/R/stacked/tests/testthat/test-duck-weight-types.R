# duck = TRUE must reproduce every panel weight_type exactly, including
# time-varying population weights

# medicaid with deterministic synthetic population (time-varying: grows at a
# state-specific rate) and a synthetic survey weight
make_pop_data <- function() {
  data(medicaid, envir = environment())
  dt <- data.table::as.data.table(medicaid)
  # deterministic, unit- and time-varying
  dt[, pop := 1e5 * (1 + (statefip %% 7) / 10) * (1 + 0.02 * (year - 2008))]
  dt[, pop_fixed := 1e5 * (1 + (statefip %% 7) / 10)]  # unit-constant
  dt[, svy_w := 1 + (statefip %% 5) / 4]
  dt[]
}

test_that("duck build_stack matches in-memory for every panel weight_type", {
  skip_if_no_duck()
  dt <- make_pop_data()

  cases <- list(
    list(wt = "population_between",  pv = "pop",       wv = NULL),
    list(wt = "pop_constant",        pv = "pop_fixed", wv = NULL),
    list(wt = "pop_total_periods",   pv = "pop",       wv = NULL),
    list(wt = "pop_period_specific", pv = "pop",       wv = NULL),
    list(wt = "sample_share",        pv = NULL,        wv = NULL),
    # survey weights combined with population weighting
    list(wt = "population_between",  pv = "pop",       wv = "svy_w"),
    list(wt = "pop_period_specific", pv = "pop",       wv = "svy_w"),
    list(wt = "pop_total_periods",   pv = "pop",       wv = "svy_w"),
    list(wt = "sample_share",        pv = NULL,        wv = "svy_w")
  )

  for (cs in cases) {
    info <- sprintf("weight_type=%s weight_var=%s", cs$wt,
                    if (is.null(cs$wv)) "NULL" else cs$wv)
    mem <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_type = cs$wt, pop_var = cs$pv,
                       weight_var = cs$wv)
    duck <- build_stack(dt, "year", "state", "adopt_year",
                        kappa_pre = 2, kappa_post = 2,
                        weight_type = cs$wt, pop_var = cs$pv,
                        weight_var = cs$wv, duck = TRUE)
    expect_duck_stack_equal(duck, mem, unit_var = "state", time_var = "year")
    duck_disconnect(duck)
  }
})

test_that("duck stackreg matches in-memory with time-varying population weights", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  dt <- make_pop_data()

  for (wt in c("pop_period_specific", "pop_total_periods")) {
    mem_stack <- build_stack(dt, "year", "state", "adopt_year",
                             kappa_pre = 2, kappa_post = 2,
                             weight_type = wt, pop_var = "pop")
    duck_stack <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 2, kappa_post = 2,
                              weight_type = wt, pop_var = "pop", duck = TRUE)

    m_mem <- stackreg(mem_stack, "uninsured", cluster_var = "state")
    m_duck <- stackreg(duck_stack, "uninsured", cluster_var = "state")
    expect_duck_model_equal(m_duck, m_mem)
    duck_disconnect(duck_stack)
  }
})

test_that("duck pop_constant validation mirrors in-memory", {
  skip_if_no_duck()
  dt <- make_pop_data()

  # time-varying pop with pop_constant must error, same message as in-memory
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_constant", pop_var = "pop", duck = TRUE),
    "varies over time within units"
  )
  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 2, kappa_post = 2,
                weight_type = "pop_period_specific", pop_var = "nope",
                duck = TRUE),
    "not found in data"
  )
})

test_that("duck deprecated weight_type aliases resolve like in-memory", {
  skip_if_no_duck()
  dt <- make_pop_data()

  mem <- build_stack(dt, "year", "state", "adopt_year",
                     kappa_pre = 2, kappa_post = 2,
                     weight_type = "pop_time_varying", pop_var = "pop")
  duck <- build_stack(dt, "year", "state", "adopt_year",
                      kappa_pre = 2, kappa_post = 2,
                      weight_type = "pop_time_varying", pop_var = "pop",
                      duck = TRUE)
  expect_identical(duck$params$weight_type, "pop_total_periods")
  expect_duck_stack_equal(duck, mem, unit_var = "state", time_var = "year")
  duck_disconnect(duck)
})
