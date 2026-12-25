# Tests for stack_levels() and stack_plot_levels()

# ---- Helper: create test stacked data ----

.make_test_stack <- function() {
  set.seed(42)
  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200),
    outcome2 = rnorm(200, mean = 5)
  )
  # Add a treatment effect post-adoption
  dt[!is.na(adopt_year) & year >= adopt_year, outcome := outcome + 2]

  build_stack(dt, "year", "state", "adopt_year",
              kappa_pre = 2, kappa_post = 2)
}


# =========================================================================
# Tests for stack_levels()
# =========================================================================

test_that("stack_levels returns correct wide-format structure", {
  stack <- .make_test_stack()
  levels <- stack_levels(stack, "outcome")

  # Should be a data.table
expect_true(data.table::is.data.table(levels))

  # Should have one row per event_time
  expected_times <- sort(unique(stack$event_time))
  expect_equal(levels$event_time, expected_times)

  # Should have exactly 3 columns with correct names
  expect_equal(names(levels),
               c("event_time", "treat_mean_outcome", "control_mean_outcome"))
})

test_that("stack_levels column names include outcome variable name", {
  stack <- .make_test_stack()

  # First outcome
  levels1 <- stack_levels(stack, "outcome")
  expect_true("treat_mean_outcome" %in% names(levels1))
  expect_true("control_mean_outcome" %in% names(levels1))

  # Second outcome - different names
  levels2 <- stack_levels(stack, "outcome2")
  expect_true("treat_mean_outcome2" %in% names(levels2))
  expect_true("control_mean_outcome2" %in% names(levels2))
})

test_that("stack_levels results can be merged for multiple outcomes", {
  stack <- .make_test_stack()
  levels1 <- stack_levels(stack, "outcome")
  levels2 <- stack_levels(stack, "outcome2")

  # Merge should work without column name conflicts
  merged <- merge(levels1, levels2, by = "event_time")
  expect_equal(nrow(merged), nrow(levels1))
  expect_equal(
    names(merged),
    c("event_time",
      "treat_mean_outcome", "control_mean_outcome",
      "treat_mean_outcome2", "control_mean_outcome2")
  )
})

test_that("stack_levels computes correct weighted means", {
  stack <- .make_test_stack()
  levels <- stack_levels(stack, "outcome")

  # Verify against manual computation for one event time
  et0 <- stack[event_time == 0]
  manual_treat <- stats::weighted.mean(
    et0[treat == 1, outcome], et0[treat == 1, q_weight]
  )
  manual_control <- stats::weighted.mean(
    et0[treat == 0, outcome], et0[treat == 0, q_weight]
  )

  expect_equal(levels[event_time == 0, treat_mean_outcome], manual_treat)
  expect_equal(levels[event_time == 0, control_mean_outcome], manual_control)
})

test_that("stack_levels reflects treatment effect in post-period", {
  stack <- .make_test_stack()
  levels <- stack_levels(stack, "outcome")

  # Treatment group should be higher in post-period (we added +2)
  post_gap <- levels[event_time >= 0,
                     mean(treat_mean_outcome - control_mean_outcome)]
  pre_gap <- levels[event_time < 0,
                    mean(treat_mean_outcome - control_mean_outcome)]

  # Post-period gap should be substantially larger than pre-period gap
  expect_true(post_gap > pre_gap + 1)
})

test_that("stack_levels supports custom weight_var", {
  stack <- .make_test_stack()
  # Create a custom weight column (e.g., mimicking q_weight_ps)
  stack[, q_weight_ps := q_weight * 1.5]

  levels_default <- stack_levels(stack, "outcome")
  levels_custom <- stack_levels(stack, "outcome", weight_var = "q_weight_ps")

  # Results should differ because weights differ
  # (unless all weights are identical, which they're not for controls)
  expect_false(
    all(levels_default$treat_mean_outcome == levels_custom$treat_mean_outcome)
  )

  # Clean up
  stack[, q_weight_ps := NULL]
})

test_that("stack_levels validates inputs: not a data.table", {
  expect_error(
    stack_levels(data.frame(x = 1), "x"),
    "must be a data.table"
  )
})

test_that("stack_levels validates inputs: missing required columns", {
  dt <- data.table::data.table(event_time = 1, treat = 1, outcome = 1)
  expect_error(
    stack_levels(dt, "outcome"),
    "Required column.*not found"
  )
})

test_that("stack_levels validates inputs: missing outcome variable", {
  stack <- .make_test_stack()
  expect_error(
    stack_levels(stack, "nonexistent"),
    "not found in stack_data"
  )
})

test_that("stack_levels validates inputs: non-numeric outcome", {
  stack <- .make_test_stack()
  stack[, char_var := "a"]
  expect_error(
    stack_levels(stack, "char_var"),
    "must be numeric"
  )
  stack[, char_var := NULL]
})

test_that("stack_levels validates inputs: missing weight column", {
  stack <- .make_test_stack()
  expect_error(
    stack_levels(stack, "outcome", weight_var = "nonexistent_weight"),
    "Required column.*not found"
  )
})


# =========================================================================
# Tests for stack_plot_levels()
# =========================================================================

test_that("stack_plot_levels returns ggplot object", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(stack, "outcome")
  expect_true(inherits(p, "ggplot"))
})

test_that("stack_plot_levels attaches levels_data attribute", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(stack, "outcome")
  ldata <- attr(p, "levels_data")

  expect_true(data.table::is.data.table(ldata))
  expect_true("treat_mean_outcome" %in% names(ldata))
  expect_true("control_mean_outcome" %in% names(ldata))
})

test_that("stack_plot_levels levels_data matches stack_levels output", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(stack, "outcome")
  ldata <- attr(p, "levels_data")
  direct <- stack_levels(stack, "outcome")

  expect_equal(ldata, direct)
})

test_that("stack_plot_levels accepts custom labels and colors", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(
    stack, "outcome",
    ylab = "My Outcome ($)",
    treat_color = "red",
    control_color = "blue",
    treat_label = "Treated States",
    control_label = "Never-Treated States"
  )
  expect_true(inherits(p, "ggplot"))
})

test_that("stack_plot_levels uses outcome_var as default ylab", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(stack, "outcome")
  # The y-axis label should be the outcome variable name
  expect_equal(p$labels$y, "outcome")
})

test_that("stack_plot_levels respects custom ylab", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()

  p <- stack_plot_levels(stack, "outcome",
                         ylab = "Reimbursement per 100 Enrollee-Months ($)")
  expect_equal(p$labels$y, "Reimbursement per 100 Enrollee-Months ($)")
})

test_that("stack_plot_levels works with custom weight_var", {
  skip_if_not_installed("ggplot2")
  stack <- .make_test_stack()
  stack[, q_weight_ps := q_weight * runif(.N, 0.8, 1.2)]

  p <- stack_plot_levels(stack, "outcome", weight_var = "q_weight_ps")
  expect_true(inherits(p, "ggplot"))

  stack[, q_weight_ps := NULL]
})
