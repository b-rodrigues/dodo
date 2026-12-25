# Tests for stack_plot()

test_that(".detect_ref_period finds missing event time from sequence gaps", {
  # Standard case: -1 is missing (gap in sequence)
  expect_equal(stacked:::.detect_ref_period(c(-3, -2, 0, 1, 2)), -1L)

  # -2 is missing (gap in sequence)
  expect_equal(stacked:::.detect_ref_period(c(-3, -1, 0, 1, 2)), -2L)

  # 0 is missing (gap in sequence)
  expect_equal(stacked:::.detect_ref_period(c(-2, -1, 1, 2)), 0L)

  # No gap - defaults to -1
  expect_equal(stacked:::.detect_ref_period(c(-2, -1, 0, 1, 2)), -1L)
})

test_that("stack_plot extracts coefficients from fixest model", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  # Create test data
  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model <- stackreg(stack, "outcome", cluster_var = "state")

  # Should return a ggplot object
  p <- stack_plot(model)
  expect_true(inherits(p, "ggplot"))
})

test_that("stack_plot handles custom parameters", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model <- stackreg(stack, "outcome")

  # Test with custom parameters
  p <- stack_plot(
    model,
    conf_level = 0.90,
    title = "Test Plot",
    xlab = "Time",
    ylab = "Effect"
  )

  expect_true(inherits(p, "ggplot"))
})

test_that("stack_plot auto-detects non-default reference period", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  # Use ref_period = -2 instead of default -1
  model <- stackreg(stack, "outcome", ref_period = -2L)

  # stack_plot should auto-detect ref_period = -2
  p <- stack_plot(model)
  expect_true(inherits(p, "ggplot"))

  # Extract the plot data to verify reference period is at -2
  plot_data <- ggplot2::ggplot_build(p)$data
  # The reference point should be at x = -2, y = 0
  # Check that -2 is in the x values
  point_data <- plot_data[[2]]  # Second layer is geom_point for estimates
  ref_point_data <- plot_data[[3]]  # Third layer is reference point
  expect_true(-2 %in% ref_point_data$x)
  expect_equal(ref_point_data$y[ref_point_data$x == -2], 0)
})

# Tests for stack_coefs()

test_that("stack_coefs returns data.table with correct structure", {
  skip_if_not_installed("fixest")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  model <- stackreg(stack, "outcome", cluster_var = "state")

  coefs <- stack_coefs(model)

  # Should be a data.table
 expect_true(inherits(coefs, "data.table"))

  # Should have required columns
  expect_true(all(c("event_time", "estimate", "se", "ci_lower", "ci_upper") %in% names(coefs)))

  # Should include reference period (with NA se)
  ref_period <- attr(coefs, "ref_period")
  expect_true(!is.null(ref_period))
  expect_true(ref_period %in% coefs$event_time)
  expect_equal(coefs[event_time == ref_period, estimate], 0)
  expect_true(is.na(coefs[event_time == ref_period, se]))
})

test_that("stack_coefs validates inputs", {
  # Not a model
  expect_error(stack_coefs("not a model"), "'model' must be a fixest or lm object")

  # Invalid conf_level
  skip_if_not_installed("fixest")
  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome = rnorm(200)
  )
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)
  model <- stackreg(stack, "outcome")

  expect_error(stack_coefs(model, conf_level = 1.5),
               "'conf_level' must be a single number between 0 and 1")
  expect_error(stack_coefs(model, conf_level = 0),
               "'conf_level' must be a single number between 0 and 1")
})

# Tests for stack_plot_compare()

test_that("stack_plot_compare creates plot with multiple models", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome1 = rnorm(200),
    outcome2 = rnorm(200, mean = 0.5)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model1 <- stackreg(stack, "outcome1", cluster_var = "state")
  model2 <- stackreg(stack, "outcome2", cluster_var = "state")

  # Direct labels (default)
  p <- stack_plot_compare(list(Outcome1 = model1, Outcome2 = model2))
  expect_true(inherits(p, "ggplot"))

  # Legend style
  p_legend <- stack_plot_compare(
    list(Outcome1 = model1, Outcome2 = model2),
    label_position = "legend"
  )
  expect_true(inherits(p_legend, "ggplot"))

  # No labels
  p_none <- stack_plot_compare(
    list(Outcome1 = model1, Outcome2 = model2),
    label_position = "none"
  )
  expect_true(inherits(p_none, "ggplot"))
})

test_that("stack_plot_compare validates inputs", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome1 = rnorm(200),
    outcome2 = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model1 <- stackreg(stack, "outcome1")
  model2 <- stackreg(stack, "outcome2")

  # Must be a list of models (not a single model)
  expect_error(stack_plot_compare(model1), "'models' must be a list with at least 2")

  # Must have at least 2 models
  expect_error(stack_plot_compare(list(M1 = model1)),
               "'models' must be a list with at least 2")

  # Must be named
  expect_error(stack_plot_compare(list(model1, model2)),
               "'models' must be a named list")

  # Wrong number of colors
  expect_error(
    stack_plot_compare(list(M1 = model1, M2 = model2), colors = "navy"),
    "'colors' must have 2 elements"
  )
})

test_that("stack_plot_compare handles custom colors", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ggplot2")

  dt <- data.table::data.table(
    state = rep(1:20, each = 10),
    year = rep(2010:2019, 20),
    adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
    outcome1 = rnorm(200),
    outcome2 = rnorm(200)
  )

  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  model1 <- stackreg(stack, "outcome1")
  model2 <- stackreg(stack, "outcome2")

  # Custom colors should work
  p <- stack_plot_compare(
    list(Outcome1 = model1, Outcome2 = model2),
    colors = c("purple", "orange")
  )
  expect_true(inherits(p, "ggplot"))
})

test_that(".nudge_overlapping_labels handles edge cases", {
  # Single row - should return unchanged
  single <- data.table::data.table(outcome = "A", estimate = 1.0)
  result <- stacked:::.nudge_overlapping_labels(single)
  expect_equal(result$label_y, 1.0)

  # Two rows, no overlap
  no_overlap <- data.table::data.table(outcome = c("A", "B"), estimate = c(0.0, 1.0))
  result2 <- stacked:::.nudge_overlapping_labels(no_overlap, min_gap = 0.05)
  expect_equal(result2$label_y, c(0.0, 1.0))

  # Two rows, overlapping
  overlap <- data.table::data.table(outcome = c("A", "B"), estimate = c(0.5, 0.51))
  result3 <- stacked:::.nudge_overlapping_labels(overlap, min_gap = 0.5)
  # Second label should be nudged up
  expect_true(result3$label_y[2] > result3$label_y[1])
})
