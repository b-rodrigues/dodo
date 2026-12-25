# Tests for add_pscore_weights()

# Helper function to create test data with propensity scores
create_test_stack_with_pscore <- function(n_units = 20, seed = 123) {
  set.seed(seed)

  dt <- data.table::data.table(
    state = rep(1:n_units, each = 10),
    year = rep(2010:2019, n_units),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = n_units * 10),
    x1 = rnorm(n_units * 10),
    outcome = rnorm(n_units * 10)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Add propensity scores (simple logistic model)
  fit <- glm(treat ~ x1, family = binomial, data = stack)
  stack[, phat := predict(fit, type = "response")]

  return(stack)
}


# ============================================================================
# Validation tests
# ============================================================================

test_that("add_pscore_weights validates stack_data input", {
  # Not a data.frame
  expect_error(
    add_pscore_weights(list(a = 1), pscore_var = "phat"),
    "must be a data.frame"
  )
})

test_that("add_pscore_weights requires build_stack output columns", {
  dt <- data.table::data.table(
    x = 1:10,
    phat = runif(10, 0.3, 0.7)
  )

  expect_error(
    add_pscore_weights(dt, pscore_var = "phat"),
    "Required column\\(s\\) not found"
  )
})

test_that("add_pscore_weights validates pscore_var exists", {
  stack <- create_test_stack_with_pscore()

  expect_error(
    add_pscore_weights(stack, pscore_var = "nonexistent"),
    "not found in data"
  )
})

test_that("add_pscore_weights validates pscore_var is numeric", {
  stack <- create_test_stack_with_pscore()
  stack[, phat_char := as.character(phat)]

  expect_error(
    add_pscore_weights(stack, pscore_var = "phat_char"),
    "must be numeric"
  )
})

test_that("add_pscore_weights errors on missing propensity scores", {
  stack <- create_test_stack_with_pscore()
  stack[1:5, phat := NA]

  expect_error(
    add_pscore_weights(stack, pscore_var = "phat"),
    "missing value"
  )
})

test_that("add_pscore_weights errors on propensity scores at boundary values", {
  stack <- create_test_stack_with_pscore()

  # Test p = 0
  stack_zero <- data.table::copy(stack)
  stack_zero[1, phat := 0]
  expect_error(
    add_pscore_weights(stack_zero, pscore_var = "phat"),
    "strictly between 0 and 1"
  )

  # Test p = 1
  stack_one <- data.table::copy(stack)
  stack_one[1, phat := 1]
  expect_error(
    add_pscore_weights(stack_one, pscore_var = "phat"),
    "strictly between 0 and 1"
  )

  # Test p < 0
  stack_neg <- data.table::copy(stack)
  stack_neg[1, phat := -0.1]
  expect_error(
    add_pscore_weights(stack_neg, pscore_var = "phat"),
    "strictly between 0 and 1"
  )

  # Test p > 1
  stack_over <- data.table::copy(stack)
  stack_over[1, phat := 1.1]
  expect_error(
    add_pscore_weights(stack_over, pscore_var = "phat"),
    "strictly between 0 and 1"
  )
})

test_that("add_pscore_weights validates weight_var if provided", {
  stack <- create_test_stack_with_pscore()

  # Non-existent weight variable
  expect_error(
    add_pscore_weights(stack, pscore_var = "phat", weight_var = "nonexistent"),
    "not found in data"
  )

  # Non-numeric weight variable
  stack[, bad_weight := "a"]
  expect_error(
    add_pscore_weights(stack, pscore_var = "phat", weight_var = "bad_weight"),
    "must be numeric"
  )

  # Non-positive weight values
  stack[, neg_weight := -1]
  expect_error(
    add_pscore_weights(stack, pscore_var = "phat", weight_var = "neg_weight"),
    "positive values"
  )
})

test_that("add_pscore_weights error message suggests trimming", {
  stack <- create_test_stack_with_pscore()
  stack[1, phat := 0]

  # Error message should include example of how to trim
  expect_error(
    add_pscore_weights(stack, pscore_var = "phat"),
    "Please trim extreme values"
  )
})


# ============================================================================
# Output structure tests
# ============================================================================

test_that("add_pscore_weights creates correct output column", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  result <- add_pscore_weights(stack, pscore_var = "phat")

  expect_true("q_weight_ps" %in% names(result))
})

test_that("add_pscore_weights allows custom output column name", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  result <- add_pscore_weights(stack, pscore_var = "phat",
                               output_col = "my_custom_weight")

  expect_true("my_custom_weight" %in% names(result))
  expect_false("q_weight_ps" %in% names(result))
})

test_that("add_pscore_weights preserves original q_weight column", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]
  original_q_weight <- data.table::copy(stack$q_weight)

  result <- add_pscore_weights(stack, pscore_var = "phat")

  expect_equal(result$q_weight, original_q_weight)
})

test_that("add_pscore_weights preserves all original columns", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]
  original_names <- names(stack)

  result <- add_pscore_weights(stack, pscore_var = "phat")

  # All original columns should still exist
  expect_true(all(original_names %in% names(result)))

  # Plus the new output column
  expect_true("q_weight_ps" %in% names(result))
})


# ============================================================================
# Computation correctness tests
# ============================================================================

test_that("add_pscore_weights produces positive weights", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  result <- add_pscore_weights(stack, pscore_var = "phat")

  expect_true(all(result$q_weight_ps > 0))
})

test_that("uniform propensity scores yield weights equal to original q_weights", {
  # When propensity score is 0.5 for everyone, IPW for controls = 0.5/0.5 = 1
  # So weights should equal original q_weights exactly

  stack <- create_test_stack_with_pscore()
  stack[, phat := 0.5]

  result <- add_pscore_weights(stack, pscore_var = "phat")

  # With uniform propensity scores (all 0.5):
  # - IPW = 1 for treated (as always)
  # - IPW = 0.5/(1-0.5) = 1 for controls
  # So the ps-adjusted weights should equal the original q_weights
  expect_equal(result$q_weight_ps, result$q_weight, tolerance = 1e-10)
})

test_that("higher propensity scores for controls lead to higher weights", {
  stack <- create_test_stack_with_pscore()

  # Two versions: one with low pscore for controls, one with high
  stack_low <- data.table::copy(stack)
  stack_high <- data.table::copy(stack)

  stack_low[treat == 0, phat := 0.2]
  stack_low[treat == 1, phat := 0.5]

  stack_high[treat == 0, phat := 0.8]
  stack_high[treat == 1, phat := 0.5]

  result_low <- add_pscore_weights(stack_low, pscore_var = "phat")
  result_high <- add_pscore_weights(stack_high, pscore_var = "phat")

  # Controls with higher propensity scores should have higher weights
  # (because they look more like treated units)
  mean_control_low <- mean(result_low[treat == 0, q_weight_ps])
  mean_control_high <- mean(result_high[treat == 0, q_weight_ps])

  expect_true(mean_control_high > mean_control_low)
})


# ============================================================================
# Integration test: compare to manual computation
# ============================================================================

test_that("add_pscore_weights matches manual IPW computation", {
  stack <- create_test_stack_with_pscore()

  # Ensure propensity scores are well-behaved
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  result <- add_pscore_weights(stack, pscore_var = "phat")

  # Manual computation following the same logic as the function
  # Step 1: Compute IPW weights
  result[, manual_ipw := fifelse(treat == 1L, 1.0, phat / (1 - phat))]

  # Step 2: Compute IPW-weighted counts at stack level
  stack_ipw_treat <- result[, sum(treat * manual_ipw)]
  stack_ipw_control <- result[, sum((1L - treat) * manual_ipw)]

  # Step 3: Compute IPW-weighted counts at sub_exp level
  result[, manual_sub_ipw_treat := sum(treat * manual_ipw), by = sub_exp]
  result[, manual_sub_ipw_control := sum((1L - treat) * manual_ipw), by = sub_exp]

  # Step 4: Compute shares
  result[, manual_treat_share := manual_sub_ipw_treat / stack_ipw_treat]
  result[, manual_control_share := manual_sub_ipw_control / stack_ipw_control]

  # Step 5: Compute Q^ps (the base Q-weight before multiplying by IPW)
  result[, manual_q_base := fifelse(
    treat == 1L,
    1.0,
    manual_treat_share / manual_control_share
  )]

  # Step 6: Final weight = IPW × Q^ps
  result[, manual_q_ps := manual_ipw * manual_q_base]

  # Compare - should be essentially identical
  expect_equal(result$q_weight_ps, result$manual_q_ps, tolerance = 1e-10)
})


# ============================================================================
# Edge cases
# ============================================================================

test_that("add_pscore_weights handles single sub-experiment", {
  set.seed(456)
  dt <- data.table::data.table(
    state = rep(1:10, each = 10),
    year = rep(2010:2019, 10),
    adopt_year = rep(c(2015, NA), each = 10, length.out = 100),
    x1 = rnorm(100),
    outcome = rnorm(100)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  fit <- glm(treat ~ x1, family = binomial, data = stack)
  stack[, phat := predict(fit, type = "response")]
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Should work without error
  result <- add_pscore_weights(stack, pscore_var = "phat")

  expect_true("q_weight_ps" %in% names(result))
  expect_true(all(result$q_weight_ps > 0))
})

test_that("add_pscore_weights works with extreme but valid propensity scores", {
  stack <- create_test_stack_with_pscore()

  # Extreme but valid propensity scores (strictly within (0, 1))
  stack[treat == 1, phat := 0.99]
  stack[treat == 0, phat := 0.01]

  # Should work without error
  result <- add_pscore_weights(stack, pscore_var = "phat")

  expect_true(all(result$q_weight_ps > 0))
  expect_true(all(is.finite(result$q_weight_ps)))
})


# ============================================================================
# Survey weights (micro data) tests
# ============================================================================

test_that("add_pscore_weights works with survey weights", {
  stack <- create_test_stack_with_pscore()

  # Ensure propensity scores are in valid range
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Add survey weights
  stack[, survey_weight := runif(.N, 0.5, 2.0)]

  result <- add_pscore_weights(stack, pscore_var = "phat",
                               weight_var = "survey_weight")

  expect_true("q_weight_ps" %in% names(result))
  expect_true(all(result$q_weight_ps > 0))
})

test_that("survey weights affect propensity-adjusted Q-weights", {
  stack <- create_test_stack_with_pscore()

  # Two versions: unit weights vs survey weights
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Without survey weights
  result_no_sw <- add_pscore_weights(stack, pscore_var = "phat")

  # With survey weights (varying)
  stack[, survey_weight := ifelse(state <= 10, 2.0, 0.5)]
  result_with_sw <- add_pscore_weights(stack, pscore_var = "phat",
                                       weight_var = "survey_weight")

  # Weights should differ
  expect_false(all(result_no_sw$q_weight_ps == result_with_sw$q_weight_ps))
})


# ============================================================================
# Robustness tests
# ============================================================================

test_that("add_pscore_weights is reproducible", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  result1 <- add_pscore_weights(stack, pscore_var = "phat")
  result2 <- add_pscore_weights(stack, pscore_var = "phat")

  expect_identical(result1$q_weight_ps, result2$q_weight_ps)
})

test_that("add_pscore_weights does not modify input data", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]
  original_names <- names(stack)
  original_nrow <- nrow(stack)

  result <- add_pscore_weights(stack, pscore_var = "phat")

  # Input should be unchanged
  expect_equal(names(stack), original_names)
  expect_equal(nrow(stack), original_nrow)
})


# ============================================================================
# data_type parameter tests
# ============================================================================

test_that("add_pscore_weights accepts data_type parameter", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Panel should work (default)
  expect_no_error(
    add_pscore_weights(stack, pscore_var = "phat", data_type = "panel")
  )

  # Repeated cross-section should work
  expect_no_error(
    add_pscore_weights(stack, pscore_var = "phat", data_type = "repeated_cross_section")
  )
})

test_that("add_pscore_weights defaults to panel data_type", {
  stack <- create_test_stack_with_pscore()
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Without specifying data_type
  result_default <- add_pscore_weights(stack, pscore_var = "phat")

  # Explicitly specifying panel
  result_panel <- add_pscore_weights(stack, pscore_var = "phat",
                                      data_type = "panel")

  # Should be identical
  expect_equal(result_default$q_weight_ps, result_panel$q_weight_ps)
})

test_that("data_type affects propensity-adjusted Q-weights for unbalanced data", {
  # Create unbalanced micro data
  set.seed(999)

  dt_list <- list()
  for (yr in 2010:2019) {
    n_obs <- if (yr < 2015) 50 else 150
    dt_list[[as.character(yr)]] <- data.table::data.table(
      id = paste0(yr, "_", 1:n_obs),
      year = yr,
      state = sample(1:20, n_obs, replace = TRUE),
      adopt_year = NA_integer_,
      x1 = rnorm(n_obs),
      perwt = runif(n_obs, 50, 200)
    )
  }
  dt <- data.table::rbindlist(dt_list)
  dt[state %in% 1:5, adopt_year := 2015L]
  dt[state %in% 6:10, adopt_year := 2016L]

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       weight_var = "perwt",
                       data_type = "repeated_cross_section")

  # Add propensity scores
  fit <- glm(treat ~ x1, family = binomial, data = stack)
  stack[, phat := predict(fit, type = "response")]
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Compare panel vs RCS
  result_panel <- add_pscore_weights(data.table::copy(stack), pscore_var = "phat",
                                      weight_var = "perwt",
                                      data_type = "panel")

  result_rcs <- add_pscore_weights(data.table::copy(stack), pscore_var = "phat",
                                    weight_var = "perwt",
                                    data_type = "repeated_cross_section")

  # Weights should differ for unbalanced data
  expect_false(isTRUE(all.equal(result_panel$q_weight_ps, result_rcs$q_weight_ps)))
})


# ============================================================================
# Q-weight recomputation tests
# ============================================================================

test_that("add_pscore_weights recomputes Q-weights from current data", {
  # This test documents that Q-weights are recomputed from the data passed

  # to add_pscore_weights(), not taken from the original q_weight column.
  # This is important when users trim data between build_stack() and
  # add_pscore_weights().

  stack <- create_test_stack_with_pscore()

  # Ensure propensity scores are valid
  stack[, phat := pmin(pmax(phat, 0.1), 0.9)]

  # Simulate user trimming: drop some rows (e.g., based on propensity score)
  # In real usage, this would be: stack <- stack[phat > 0.05 & phat < 0.95]
  n_original <- nrow(stack)
  stack_trimmed <- stack[sample(.N, floor(.N * 0.8))]  # Drop 20% of rows

  # The original q_weight column is now incorrect for the trimmed data
  # because it was computed with different cell counts
  original_q_weights <- stack_trimmed$q_weight

  # add_pscore_weights should compute NEW Q-weights based on current data
  result <- add_pscore_weights(stack_trimmed, pscore_var = "phat")

  # The q_weight_ps should be based on the trimmed data's composition,
  # not the original q_weight column (which is preserved but stale)
  expect_true("q_weight_ps" %in% names(result))
  expect_true(all(result$q_weight_ps > 0))

  # The original q_weight column should still be preserved (unchanged)
  expect_equal(result$q_weight, original_q_weights)
})
