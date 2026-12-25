# Tests for stack_summary(): the timing-group decomposition table and the two
# aggregation identities that connect the per-cohort ATTs to the stacked TWFE
# estimates. These identities are numerically delicate, so the tests below pin
# them on small deterministic built-in datasets (signflip, medicaid).

tol <- 1e-8

# The documented columns of the $table element (per-cohort rows + a Total row).
summary_cols <- c("sub_exp", "n_obs", "obs_share", "n_treated_units",
                  "treated_obs_share", "w_precision", "w_corrective",
                  "w_diff", "att", "se", "p_value")


# =========================================================================
# Structure of the returned object and $table
# =========================================================================

test_that("stack_summary returns a stack_summary object with documented table", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  sm <- stack_summary(stack, "uninsured", fe = "saturated", model = "att")

  expect_s3_class(sm, "stack_summary")
  expect_true(data.table::is.data.table(sm$table))

  # Exactly the documented columns, in order.
  expect_equal(names(sm$table), summary_cols)

  # One row per sub-experiment plus a pooled Total row (sub_exp = NA).
  cohorts <- sort(unique(stack$sub_exp))
  expect_equal(nrow(sm$table), length(cohorts) + 1L)
  expect_equal(sum(is.na(sm$table$sub_exp)), 1L)
  expect_equal(sort(sm$table$sub_exp[!is.na(sm$table$sub_exp)]), cohorts)

  # The Total row is the last row.
  expect_true(is.na(sm$table$sub_exp[nrow(sm$table)]))
})

test_that("stack_summary Total row aggregates the per-cohort rows", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  sm <- stack_summary(stack, "uninsured", fe = "saturated", model = "att")

  tab <- sm$table
  cohorts <- tab[!is.na(sub_exp)]
  total <- tab[is.na(sub_exp)]

  expect_equal(total$n_obs, sum(cohorts$n_obs))
  expect_equal(total$n_treated_units, sum(cohorts$n_treated_units))
  expect_equal(total$obs_share, sum(cohorts$obs_share), tolerance = tol)
  expect_equal(total$w_corrective, sum(cohorts$w_corrective), tolerance = tol)
  expect_equal(total$w_precision, sum(cohorts$w_precision), tolerance = tol)

  # Shares sum to one across cohorts.
  expect_equal(sum(cohorts$obs_share), 1, tolerance = tol)
  expect_equal(sum(cohorts$w_corrective), 1, tolerance = tol)
  expect_equal(sum(cohorts$w_precision), 1, tolerance = tol)
})


# =========================================================================
# Aggregation identity #2: corrective (Q-weighted) weights
#   sum(w_corrective * att) == corrective$twfe (the Q-weighted stacked TWFE,
#   i.e. the pooled ATT). This holds for BOTH the interacted and the saturated
#   TWFE, so it needs no optional dependency.
# =========================================================================

test_that("corrective-weighted ATTs equal the Q-weighted stacked TWFE (saturated)", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  sm <- stack_summary(stack, "uninsured", fe = "saturated", model = "att",
                      cluster_var = "state")

  cohorts <- sm$table[!is.na(sub_exp)]
  agg <- sum(cohorts$w_corrective * cohorts$att)

  # The stored weighted-sum matches the recomputed one ...
  expect_equal(agg, sm$corrective$weighted_sum, tolerance = tol)
  # ... and both equal the pooled (Q-weighted) TWFE coefficient.
  expect_equal(agg, sm$corrective$twfe, tolerance = tol)
  # The corrective TWFE is exactly the pooled ATT.
  expect_equal(sm$corrective$twfe, sm$pooled$estimate, tolerance = tol)
})


# =========================================================================
# Aggregation identity #1: precision (unweighted) weights
#   sum(w_precision * att) == precision$twfe (the unweighted stacked TWFE).
#   This identity is exact ONLY for the canonical interacted stacked TWFE
#   (unit^sub_exp + time^sub_exp), which requires fixest.
# =========================================================================

test_that("both aggregation identities hold for the interacted stacked TWFE", {
  skip_if_not_installed("fixest")
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  sm <- stack_summary(stack, "uninsured", fe = "interacted", model = "att",
                      cluster_var = "state")

  expect_equal(sm$fe, "interacted")

  cohorts <- sm$table[!is.na(sub_exp)]

  # Precision identity: unweighted stacked TWFE.
  agg_prec <- sum(cohorts$w_precision * cohorts$att)
  expect_equal(agg_prec, sm$precision$weighted_sum, tolerance = tol)
  expect_equal(agg_prec, sm$precision$twfe, tolerance = tol)

  # Corrective identity: Q-weighted stacked TWFE.
  agg_corr <- sum(cohorts$w_corrective * cohorts$att)
  expect_equal(agg_corr, sm$corrective$weighted_sum, tolerance = tol)
  expect_equal(agg_corr, sm$corrective$twfe, tolerance = tol)
})

test_that("interacted identities also hold for the event-study model", {
  skip_if_not_installed("fixest")
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  # fe = "interacted" and model = "event_study" are the defaults.
  sm <- stack_summary(stack, "uninsured", cluster_var = "state")
  expect_equal(sm$fe, "interacted")
  expect_equal(sm$model, "event_study")

  cohorts <- sm$table[!is.na(sub_exp)]
  expect_equal(sum(cohorts$w_precision * cohorts$att), sm$precision$twfe,
               tolerance = tol)
  expect_equal(sum(cohorts$w_corrective * cohorts$att), sm$corrective$twfe,
               tolerance = tol)
})


# =========================================================================
# Design divergence: D == sum(abs(w_precision - w_corrective))
# =========================================================================

test_that("D equals the summed absolute precision-corrective weight gap", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  sm <- stack_summary(stack, "uninsured", fe = "saturated", model = "att")

  cohorts <- sm$table[!is.na(sub_exp)]
  d_manual <- sum(abs(cohorts$w_precision - cohorts$w_corrective))
  expect_equal(sm$D, d_manual, tolerance = tol)

  # w_diff is exactly w_precision - w_corrective.
  expect_equal(cohorts$w_diff, cohorts$w_precision - cohorts$w_corrective,
               tolerance = tol)

  # The reported D-gap is the largest single-cohort |w^S - w^T|.
  gaps <- abs(cohorts$w_diff)
  expect_equal(sm$d_gap$gap, max(gaps), tolerance = tol)
  expect_equal(sm$d_gap$cohort, cohorts$sub_exp[which.max(gaps)])
})


# =========================================================================
# A single-cohort design is a clean deterministic check: with one timing
# group the precision and corrective weights are both 1, D = 0, and both
# aggregates trivially equal the lone cohort ATT.
# =========================================================================

test_that("single-cohort stack gives unit weights, D = 0, and exact identities", {
  data(signflip)
  # kappa_post = 2 drops the later cohort (adopt_year 5 lacks enough post
  # periods), leaving a single timing group.
  stack <- build_stack(signflip, "year", "id", "adopt_year",
                       kappa_pre = 3, kappa_post = 2)
  expect_equal(length(unique(stack$sub_exp)), 1L)

  sm <- stack_summary(stack, "outcome", fe = "saturated", model = "att")
  cohorts <- sm$table[!is.na(sub_exp)]

  expect_equal(cohorts$w_precision, 1, tolerance = tol)
  expect_equal(cohorts$w_corrective, 1, tolerance = tol)
  expect_equal(sm$D, 0, tolerance = tol)

  expect_equal(sum(cohorts$w_precision * cohorts$att), sm$precision$twfe,
               tolerance = tol)
  expect_equal(sum(cohorts$w_corrective * cohorts$att), sm$corrective$twfe,
               tolerance = tol)
})


# =========================================================================
# weight_type != "unit_weights": population/survey weighting recasts the
# masses, so w_corrective, w_precision and D move onto the population basis,
# while the corrective identity still holds exactly.
# =========================================================================

test_that("population weighting recasts the masses and labels the basis", {
  data(medicaid)
  dt <- data.table::as.data.table(data.table::copy(medicaid))
  # Constant-within-unit population so pop_constant is well defined.
  dt[, population := 100 + as.integer(statefip)]

  stack_pop <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2,
                           weight_type = "pop_constant", pop_var = "population")
  sm_pop <- stack_summary(stack_pop, "uninsured", fe = "saturated",
                          model = "att", cluster_var = "state")

  expect_equal(sm_pop$weight_type, "pop_constant")
  expect_match(sm_pop$weight_basis, "population")

  # The corrective identity survives the mass recast.
  cohorts <- sm_pop$table[!is.na(sub_exp)]
  expect_equal(sum(cohorts$w_corrective * cohorts$att), sm_pop$corrective$twfe,
               tolerance = tol)
  # And D is still the summed absolute weight gap on the new basis.
  expect_equal(sm_pop$D,
               sum(abs(cohorts$w_precision - cohorts$w_corrective)),
               tolerance = tol)

  # The population masses genuinely differ from the unit-count weights.
  stack_unit <- build_stack(dt, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2)
  sm_unit <- stack_summary(stack_unit, "uninsured", fe = "saturated",
                           model = "att")
  w_pop <- cohorts$w_corrective
  w_unit <- sm_unit$table[!is.na(sub_exp)]$w_corrective
  expect_false(isTRUE(all.equal(w_pop, w_unit)))
})


# =========================================================================
# fe = "saturated" fallback: requesting the interacted TWFE without a usable
# time_var (or without fixest) emits the documented warning and falls back.
# Forcing time_var to a non-existent column triggers the fallback regardless
# of whether fixest is installed.
# =========================================================================

test_that("interacted fe falls back to saturated with a warning when infeasible", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  expect_warning(
    stack_summary(stack, "uninsured", fe = "interacted", model = "att",
                  time_var = "__no_such_col__"),
    "Falling back to fe = 'saturated'"
  )

  sm <- suppressWarnings(
    stack_summary(stack, "uninsured", fe = "interacted", model = "att",
                  time_var = "__no_such_col__")
  )
  expect_equal(sm$fe, "saturated")
  # The corrective identity still holds on the fallback fit.
  cohorts <- sm$table[!is.na(sub_exp)]
  expect_equal(sum(cohorts$w_corrective * cohorts$att), sm$corrective$twfe,
               tolerance = tol)
})
