#' Create an Event Study Plot
#'
#' Creates a visualization of event study coefficients from a stacked
#' difference-in-differences regression.
#'
#' @param model A model object from \code{\link{stackreg}} or a \pkg{fixest}
#'   model estimated on stacked data.
#' @param conf_level Numeric. Confidence level for intervals. Default is 0.95.
#' @param ref_line Logical. Whether to draw a horizontal reference line at
#'   zero. Default is TRUE.
#' @param xlab Character. Label for the x-axis. Default is "Event Time".
#' @param ylab Character. Label for the y-axis. Default is "Estimate".
#' @param title Character or NULL. Plot title. Default is NULL (no title).
#' @param point_color Character. Fill color for the point estimates.
#'   Default is the package highlight color "#E64173".
#' @param ci_color Character. Color for confidence intervals.
#'   Default is the package highlight color "#E64173".
#' @param point_size Numeric. Size of point estimates. Default is 2.
#' @param line_width Numeric. Width of confidence interval lines. Default is 0.5.
#' @param show_avg_att Logical. Whether to display the average post-period ATT
#'   on the plot. Default is TRUE if the model has an \code{avg_post_att}
#'   attribute (i.e., was created by \code{\link{stackreg}}).
#' @param combine Character, for \code{stackreg_groups} objects from
#'   \code{stackreg(by_group = TRUE)}: \code{"overlay"} (default) draws
#'   all cohorts in one panel with point area proportional to each
#'   cohort's aggregation weight; \code{"facet"} gives one panel per
#'   cohort with the weight in the panel label.
#' @param include_overall Logical, for \code{stackreg_groups} objects:
#'   overlay the pooled estimate as a black reference series (event
#'   studies) -- the cohort ATT plot always shows the pooled ATT as a
#'   dashed line. Default TRUE.
#'
#' @return A \code{ggplot2} object if \pkg{ggplot2} is available. If not,
#'   creates a base R plot and returns NULL invisibly.
#'
#' @details
#' For \pkg{fixest} models, this function extracts the interaction coefficients
#' between treatment and event time indicators. These represent the difference
#' in outcomes between treated and control groups at each event time, relative
#' to the reference period.
#'
#' The reference period is automatically detected by finding the missing
#' event time in the coefficient sequence. For example, if the model has
#' coefficients for event times -3, -2, 0, 1, 2, the function infers that
#' -1 is the reference period and displays it as an open circle at zero.
#'
#' Pre-treatment coefficients (event time < 0) should be approximately zero
#' if the parallel trends assumption holds. Post-treatment coefficients
#' (event time >= 0) represent the dynamic treatment effects.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#'
#' # Create example data
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   outcome = rnorm(200)
#' )
#'
#' # Build stack and fit model
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#' model <- stackreg(stack, "outcome", cluster_var = "state")
#'
#' # Create plot
#' stack_plot(model)
#' }
#'
#' @seealso \code{\link{stackreg}} for fitting the regression model.
#'
#' @export
stack_plot <- function(model,
                       conf_level = 0.95,
                       ref_line = TRUE,
                       xlab = "Event Time",
                       ylab = "Estimate",
                       title = NULL,
                       point_color = "#E64173",
                       ci_color = "#E64173",
                       point_size = 2,
                       line_width = 0.5,
                       show_avg_att = NULL,
                       combine = c("overlay", "facet"),
                       include_overall = TRUE) {

  # Per-timing-group objects from stackreg(by_group = TRUE): overlay or
  # facet the cohorts; for model = "att" this is a cohort coefficient plot
  if (inherits(model, "stackreg_groups")) {
    return(.stack_plot_groups(model, combine = combine,
                              include_overall = include_overall,
                              title = title,
                              xlab = if (identical(xlab, "Event Time")) NULL else xlab,
                              ylab = ylab, conf_level = conf_level))
  }

  # Extract coefficients and standard errors
  coef_data <- .extract_event_coefs(model, conf_level)

  if (is.null(coef_data) || nrow(coef_data) == 0) {
    stop("Could not extract event study coefficients from model",
         call. = FALSE)
  }

  # Get average post-period ATT if available
  avg_att <- attr(model, "avg_post_att")

  # Determine whether to show average ATT
  if (is.null(show_avg_att)) {
    show_avg_att <- !is.null(avg_att) && !is.na(avg_att$estimate)
  }

  # Check if ggplot2 is available
  has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)

  if (has_ggplot2) {
    .stack_plot_ggplot(coef_data, conf_level, ref_line, xlab, ylab, title,
                       point_color, ci_color, point_size, line_width,
                       avg_att, show_avg_att)
  } else {
    message("Package 'ggplot2' not available. Using base R graphics.",
            "\nInstall ggplot2 for better plots: install.packages('ggplot2')")
    .stack_plot_base(coef_data, ref_line, xlab, ylab, title, avg_att, show_avg_att)
    invisible(NULL)
  }
}


#' Extract event study coefficients from model
#' @noRd
.extract_event_coefs <- function(model, conf_level) {

  alpha <- 1 - conf_level
  z <- stats::qnorm(1 - alpha / 2)

  if (inherits(model, "fixest")) {
    # For fixest models, extract treat:event_time interaction terms
    coefs <- stats::coef(model)
    se <- sqrt(diag(stats::vcov(model)))

    # Find interaction terms (treat:event_time::X)
    coef_names <- names(coefs)
    # Pattern: treat:event_time::(-?\d+)
    pattern <- "^treat:event_time::(-?[0-9]+)$"
    is_interaction <- grepl(pattern, coef_names)

    if (!any(is_interaction)) {
      # i(event_time, treat, ref) naming (stackreg fe = "interacted")
      pattern <- "^event_time::(-?[0-9]+):treat$"
      is_interaction <- grepl(pattern, coef_names)
    }

    if (!any(is_interaction)) {
      # Try alternative pattern for different fixest versions
      pattern <- "^treat:i\\(event_time.*=(-?[0-9]+)\\)$"
      is_interaction <- grepl(pattern, coef_names)
    }

    if (!any(is_interaction)) {
      return(NULL)
    }

    interaction_names <- coef_names[is_interaction]
    interaction_coefs <- coefs[is_interaction]
    interaction_se <- se[is_interaction]

    # Extract event times from names
    event_times <- suppressWarnings(
      as.integer(gsub(".*::(-?[0-9]+)$", "\\1", interaction_names))
    )
    if (any(is.na(event_times))) {
      event_times <- suppressWarnings(as.integer(
        gsub("^event_time::(-?[0-9]+):treat$", "\\1", interaction_names)
      ))
    }
    if (any(is.na(event_times))) {
      event_times <- suppressWarnings(as.integer(
        gsub(".*=(-?[0-9]+)\\)$", "\\1", interaction_names)
      ))
    }

    coef_data <- data.table::data.table(
      event_time = event_times,
      estimate = interaction_coefs,
      se = interaction_se,
      ci_lower = interaction_coefs - z * interaction_se,
      ci_upper = interaction_coefs + z * interaction_se
    )

  } else if (inherits(model, "lm")) {
    # For lm models, extract treat:event_time_f interaction terms
    coefs <- stats::coef(model)
    se <- sqrt(diag(stats::vcov(model)))

    coef_names <- names(coefs)
    # Pattern: treat:event_time_fX
    pattern <- "^treat:event_time_f(-?[0-9]+)$"
    is_interaction <- grepl(pattern, coef_names)

    if (!any(is_interaction)) {
      return(NULL)
    }

    interaction_names <- coef_names[is_interaction]
    interaction_coefs <- coefs[is_interaction]
    interaction_se <- se[is_interaction]

    event_times <- as.integer(gsub(pattern, "\\1", interaction_names))

    coef_data <- data.table::data.table(
      event_time = event_times,
      estimate = interaction_coefs,
      se = interaction_se,
      ci_lower = interaction_coefs - z * interaction_se,
      ci_upper = interaction_coefs + z * interaction_se
    )

  } else {
    stop("Model class '", class(model)[1], "' not supported", call. = FALSE)
  }

  # Sort by event time
  data.table::setorder(coef_data, event_time)

  # Detect reference period (from formula for fixest, or from sequence gaps)
  ref_period <- .detect_ref_period(coef_data$event_time, model)
  attr(coef_data, "ref_period") <- ref_period

  return(coef_data)
}


#' Detect reference period from model or event times
#'
#' For fixest models, extracts the reference from the formula.
#' Otherwise, finds the missing integer in the sequence of event times.
#' @noRd
.detect_ref_period <- function(event_times, model = NULL) {
  # For fixest models, try to extract ref from formula
  if (!is.null(model) && inherits(model, "fixest")) {
    fml_str <- deparse(model$fml)
    # Look for ref = X pattern in i(event_time, ref = X)
    ref_match <- regmatches(fml_str, regexpr("ref\\s*=\\s*-?[0-9]+", fml_str))
    if (length(ref_match) > 0 && nchar(ref_match) > 0) {
      ref_val <- as.integer(gsub("ref\\s*=\\s*", "", ref_match))
      if (!is.na(ref_val)) {
        return(ref_val)
      }
    }
  }

  # Fallback: detect from event_times sequence
  if (length(event_times) == 0) {
    return(-1L)  # Default fallback
  }

  # Create the full sequence from min to max
  full_seq <- seq(min(event_times), max(event_times))

  # Find the missing value(s)
  missing <- setdiff(full_seq, event_times)

  if (length(missing) == 1) {
    return(as.integer(missing))
  } else if (length(missing) == 0) {
    # No gap found - default to -1 (most common reference period)
    return(-1L)
  } else {
    # Multiple gaps - return the one closest to -1 (most common reference)
    return(as.integer(missing[which.min(abs(missing - (-1)))]))
  }
}


#' Compute integer breaks for x-axis
#'
#' Returns a sequence of integers for x-axis tick marks. Uses step size of 1
#' for typical event studies, larger steps for very long event windows.
#' @noRd
.compute_integer_breaks <- function(event_times) {
  event_range <- range(event_times)
  n_events <- diff(event_range) + 1L

 # Choose step size based on range to avoid crowded axes
  if (n_events <= 12) {
    step <- 1L
  } else if (n_events <= 24) {
    step <- 2L
  } else {
    step <- 5L
  }

  seq(from = event_range[1], to = event_range[2], by = step)
}


#' Create event study plot with ggplot2
#' @noRd
.stack_plot_ggplot <- function(coef_data, conf_level, ref_line, xlab, ylab,
                                title, point_color, ci_color,
                                point_size, line_width,
                                avg_att = NULL, show_avg_att = FALSE) {

  # Get detected reference period
  ref_period_val <- attr(coef_data, "ref_period")
  if (is.null(ref_period_val)) ref_period_val <- -1L

  # Add reference period with estimate = 0, no CI
  ref_period <- data.table::data.table(
    event_time = ref_period_val,
    estimate = 0,
    se = NA_real_,
    ci_lower = NA_real_,
    ci_upper = NA_real_
  )

  # Combine with coefficient data (reference period may already be excluded)
  if (!(ref_period_val %in% coef_data$event_time)) {
    plot_data <- data.table::rbindlist(list(coef_data, ref_period))
    data.table::setorder(plot_data, event_time)
  } else {
    plot_data <- coef_data
  }

  # Calculate integer x-axis breaks
  x_breaks <- .compute_integer_breaks(plot_data$event_time)

  # Build plot
  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$event_time,
                                    y = .data$estimate)) +
    # Confidence intervals (vertical lines without caps)
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
      color = ci_color,
      linewidth = line_width,
      na.rm = TRUE
    ) +
    # Point estimates: fillable circle, black border (house convention)
    ggplot2::geom_point(
      data = plot_data[!is.na(plot_data$se)],
      shape = 21,
      fill = point_color,
      color = "black",
      size = point_size,
      stroke = 0.7
    ) +
    # Reference period point (open circle, black border)
    ggplot2::geom_point(
      data = plot_data[is.na(plot_data$se)],
      shape = 21,
      fill = "white",
      color = "black",
      size = point_size,
      stroke = 0.7
    ) +
    ggplot2::labs(x = xlab, y = ylab, title = title) +
    ggplot2::scale_x_continuous(breaks = x_breaks) +
    .stacked_theme()

  if (ref_line) {
    p <- p + ggplot2::geom_hline(yintercept = 0, color = "grey70",
                                  linewidth = 0.4)
  }

  # Add vertical line at treatment onset
  if (0 %in% plot_data$event_time || any(plot_data$event_time > 0)) {
    p <- p + ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed",
                                  linewidth = 0.6)
  }

  # Add average post-period ATT: a wide-dash reference line in the series
  # color across the post window, plus the text annotation
  if (show_avg_att && !is.null(avg_att) && !is.na(avg_att$estimate)) {
    p <- p + ggplot2::annotate(
      "segment",
      x = -0.5, xend = max(plot_data$event_time) + 0.5,
      y = avg_att$estimate, yend = avg_att$estimate,
      color = point_color, linetype = "longdash", linewidth = 0.7
    )
    att_label <- sprintf("Avg. post-period ATT: %.3f (%.3f)",
                         avg_att$estimate, avg_att$se)
    # Position in upper right of plot (right-aligned)
    p <- p + ggplot2::annotate(
      "text",
      x = max(plot_data$event_time),
      y = Inf,
      label = att_label,
      hjust = 1,
      vjust = 1.5,
      size = 3.5,
      color = "gray30",
      family = .stacked_font()
    )
  }

  return(p)
}


#' Create event study plot with base R
#' @noRd
.stack_plot_base <- function(coef_data, ref_line, xlab, ylab, title,
                              avg_att = NULL, show_avg_att = FALSE) {

  # Get detected reference period
  ref_period_val <- attr(coef_data, "ref_period")
  if (is.null(ref_period_val)) ref_period_val <- -1L

  # Add reference period with estimate = 0 if not present
  if (!(ref_period_val %in% coef_data$event_time)) {
    ref_period <- data.table::data.table(
      event_time = ref_period_val,
      estimate = 0,
      se = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_
    )
    plot_data <- data.table::rbindlist(list(coef_data, ref_period))
    data.table::setorder(plot_data, event_time)
  } else {
    plot_data <- coef_data
  }

  # Set up plot
  ylim <- range(c(plot_data$ci_lower, plot_data$ci_upper, 0), na.rm = TRUE)
  xlim <- range(plot_data$event_time)

  # Calculate integer x-axis breaks
  x_breaks <- .compute_integer_breaks(plot_data$event_time)

  # Create empty plot first (suppress default x-axis)
  graphics::plot(
    NULL,
    xlim = xlim, ylim = ylim,
    xlab = xlab, ylab = ylab, main = title,
    xaxt = "n"
  )

  # Add custom x-axis with integer breaks
  graphics::axis(1, at = x_breaks)

  # Add reference line at zero
  if (ref_line) {
    graphics::abline(h = 0, lty = 2, col = "gray60")
  }

  # Add vertical line at treatment
  graphics::abline(v = -0.5, lty = 3, col = "gray60")

  # Add confidence intervals (highlight color, no caps)
  est_data <- plot_data[!is.na(plot_data$se)]
  graphics::segments(
    x0 = est_data$event_time,
    y0 = est_data$ci_lower,
    y1 = est_data$ci_upper,
    col = "#E64173"
  )

  # Add estimated points (highlight fill, black border)
  graphics::points(
    est_data$event_time, est_data$estimate,
    pch = 21, col = "black", bg = "#E64173"
  )

  # Add reference period point (open circle)
  ref_data <- plot_data[is.na(plot_data$se)]
  if (nrow(ref_data) > 0) {
    graphics::points(
      ref_data$event_time, ref_data$estimate,
      pch = 21, col = "black", bg = "white", lwd = 1.5
    )
  }

  # Add average post-period ATT annotation
  if (show_avg_att && !is.null(avg_att) && !is.na(avg_att$estimate)) {
    att_label <- sprintf("Avg. post-period ATT: %.3f (%.3f)",
                         avg_att$estimate, avg_att$se)
    # Position in upper right (right-aligned)
    graphics::text(
      x = xlim[2],
      y = ylim[2],
      labels = att_label,
      adj = c(1, 1.2),
      cex = 0.9,
      col = "gray30"
    )
  }

  invisible(NULL)
}


#' Compare Event Study Plots from Multiple Models
#'
#' Creates a single plot comparing event study coefficients from multiple
#' stacked difference-in-differences regressions. This is useful when
#' estimating the same event study specification on different outcome
#' variables.
#'
#' @param models A named list of model objects. Each model should be from
#'   \code{\link{stackreg}} or a \pkg{fixest} model estimated on stacked data.
#'   The names become the labels for each series (e.g.,
#'   \code{list(Uninsurance = model1, Employment = model2)}).
#' @param conf_level Numeric. Confidence level for intervals. Default is 0.95.
#' @param ref_line Logical. Whether to draw a horizontal reference line at
#'   zero. Default is TRUE.
#' @param xlab Character. Label for the x-axis. Default is "Event Time".
#' @param ylab Character. Label for the y-axis. Default is "Estimate".
#' @param title Character or NULL. Plot title. Default is NULL (no title).
#' @param colors Character vector or NULL. Colors for each model series.
#'   If NULL (default), uses a built-in palette. Should have one color per
#'   model if specified.
#' @param label_position Character. How to label the different series:
#'   \describe{
#'     \item{"direct"}{(Default) Labels placed at the end of each line.
#'       Clean, Tufte-style approach that avoids legends.
#'     }
#'     \item{"legend"}{Traditional legend placed according to
#'       \code{legend_position}.}
#'     \item{"none"}{No labels. Useful if you want to add custom annotations.}
#'   }
#' @param legend_title Character. Title for the legend. Only used when
#'   \code{label_position = "legend"}. Default is "Outcome".
#' @param legend_position Character. Position of legend when
#'
#'   \code{label_position = "legend"}. One of "right", "left", "top",
#'   "bottom". Default is "right".
#' @param point_size Numeric. Size of point estimates. Default is 2.
#' @param line_width Numeric. Width of confidence interval lines. Default is 0.5.
#' @param dodge_width Numeric. Horizontal offset between series at the same
#'   event time to avoid overlap. Default is 0.2.
#'
#' @return A \code{ggplot2} object.
#'
#' @details
#' This function requires \pkg{ggplot2} to be installed.
#'
#' When comparing multiple outcomes, the function extracts the treatment
#' x event-time interaction coefficients from each model and plots them
#' on the same axes. Points are slightly offset horizontally (dodged) to
#' avoid overlap.
#'
#' The direct labeling approach (default) places outcome names at the end
#' of each event study line, which is often cleaner than a separate legend.
#' Labels are color-matched to their series.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#'
#' # Create example data with two outcomes
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   outcome1 = rnorm(200),
#'   outcome2 = rnorm(200, mean = 0.5)
#' )
#'
#' # Build stack
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#'
#' # Fit models on different outcomes
#' model1 <- stackreg(stack, "outcome1", cluster_var = "state")
#' model2 <- stackreg(stack, "outcome2", cluster_var = "state")
#'
#' # Compare with direct labels (default)
#' stack_plot_compare(list(Outcome1 = model1, Outcome2 = model2))
#'
#' # Compare with traditional legend
#' stack_plot_compare(
#'   list(Outcome1 = model1, Outcome2 = model2),
#'   label_position = "legend"
#' )
#'
#' # Custom colors
#' stack_plot_compare(
#'   list(Outcome1 = model1, Outcome2 = model2),
#'   colors = c("navy", "firebrick")
#' )
#' }
#'
#' @seealso \code{\link{stack_plot}} for single-model plots,
#'   \code{\link{stack_coefs}} for extracting coefficients,
#'   \code{\link{stackreg}} for fitting the regression model.
#'
#' @export
stack_plot_compare <- function(models,
                                conf_level = 0.95,
                                ref_line = TRUE,
                                xlab = "Event Time",
                                ylab = "Estimate",
                                title = NULL,
                                colors = NULL,
                                label_position = c("direct", "legend", "none"),
                                legend_title = "Outcome",
                                legend_position = "right",
                                point_size = 2,
                                line_width = 0.5,
                                dodge_width = 0.2) {

  # Check ggplot2 availability
 if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for stack_plot_compare(). ",
         "Install it with: install.packages('ggplot2')", call. = FALSE)
  }

  # Validate inputs
  label_position <- match.arg(label_position)

  # Check if models is a proper list of models (not a single model object)
  # Single model objects (fixest, lm) are also lists in R, so we need to check
  # if it's a model class or a plain list containing models
  is_single_model <- inherits(models, c("fixest", "lm"))
  if (is_single_model || !is.list(models) || length(models) < 2) {
    stop("'models' must be a list with at least 2 model objects.\n",
         "Example: list(Y1 = model1, Y2 = model2)\n",
         "For a single model, use stack_plot() instead.", call. = FALSE)
  }

  if (is.null(names(models)) || any(names(models) == "")) {
    stop("'models' must be a named list. Names are used as labels.\n",
         "Example: list(Uninsurance = model1, Employment = model2)",
         call. = FALSE)
  }

  # Extract coefficients from each model
  coef_list <- lapply(seq_along(models), function(i) {
    model <- models[[i]]
    name <- names(models)[i]

    coef_data <- .extract_event_coefs(model, conf_level)

    if (is.null(coef_data) || nrow(coef_data) == 0) {
      stop(sprintf("Could not extract coefficients from model '%s'", name),
           call. = FALSE)
    }

    # Add reference period
    ref_period <- attr(coef_data, "ref_period")
    if (!is.null(ref_period) && !(ref_period %in% coef_data$event_time)) {
      ref_row <- data.table::data.table(
        event_time = ref_period,
        estimate = 0,
        se = NA_real_,
        ci_lower = NA_real_,
        ci_upper = NA_real_
      )
      coef_data <- data.table::rbindlist(list(coef_data, ref_row))
      data.table::setorder(coef_data, event_time)
    }

    coef_data[, outcome := name]
    coef_data
  })

  # Combine all coefficients
  plot_data <- data.table::rbindlist(coef_list)

  # Set outcome as factor to preserve order
  plot_data[, outcome := factor(outcome, levels = names(models))]

  # Set up colors
  n_models <- length(models)
  if (is.null(colors)) {
    # Default palette: house highlight first, neutral grey second, then
    # distinct colors for additional series
    default_colors <- c("#E64173", "grey45", "navy", "forestgreen",
                        "darkorange", "purple4", "turquoise4", "firebrick")
    colors <- default_colors[seq_len(min(n_models, length(default_colors)))]
    if (n_models > length(default_colors)) {
      # Fall back to hcl palette for many models
      colors <- grDevices::hcl.colors(n_models, palette = "Dark 2")
    }
  } else if (length(colors) != n_models) {
    stop(sprintf("'colors' must have %d elements (one per model)", n_models),
         call. = FALSE)
  }

  # Calculate integer x-axis breaks
  x_breaks <- .compute_integer_breaks(plot_data$event_time)

  # Build the plot
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$event_time, y = .data$estimate,
                 color = .data$outcome, group = .data$outcome)
  ) +
    # Confidence intervals
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
      linewidth = line_width,
      position = ggplot2::position_dodge(width = dodge_width),
      na.rm = TRUE
    ) +
    # Estimated points (filled)
    ggplot2::geom_point(
      data = plot_data[!is.na(plot_data$se)],
      size = point_size,
      position = ggplot2::position_dodge(width = dodge_width)
    ) +
    # Reference period points (open circles)
    ggplot2::geom_point(
      data = plot_data[is.na(plot_data$se)],
      shape = 1,
      size = point_size,
      stroke = 1.2,
      position = ggplot2::position_dodge(width = dodge_width)
    ) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_x_continuous(breaks = x_breaks) +
    ggplot2::labs(x = xlab, y = ylab, title = title, color = legend_title) +
    .stacked_theme()

  # Reference line at zero
  if (ref_line) {
    p <- p + ggplot2::geom_hline(yintercept = 0, color = "grey70",
                                  linewidth = 0.4)
  }

  # Vertical line at treatment onset
  if (0 %in% plot_data$event_time || any(plot_data$event_time > 0)) {
    p <- p + ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed",
                                  linewidth = 0.6)
  }

  # Handle labeling
  if (label_position == "direct") {
    # Direct labels at end of each series
    p <- .add_direct_labels(p, plot_data, colors, names(models), point_size)
  } else if (label_position == "legend") {
    # Traditional legend
    p <- p + ggplot2::theme(legend.position = legend_position)
  } else {
    # No labels
    p <- p + ggplot2::theme(legend.position = "none")
  }

  return(p)
}


#' Add direct labels to multi-model plot
#' @noRd
.add_direct_labels <- function(p, plot_data, colors, outcome_names, point_size) {

  # Find the rightmost point for each outcome
  max_event <- max(plot_data$event_time)

  # Get the estimate at max event time for each outcome
  label_data <- plot_data[event_time == max_event]

  # Calculate label positions - small offset to the right
  x_offset <- 0.3
  label_data[, label_x := max_event + x_offset]

  # Check for overlapping labels and nudge if needed
  label_data <- .nudge_overlapping_labels(label_data, min_gap = 0.08)

  # Add labels
  p <- p +
    ggplot2::geom_text(
      data = label_data,
      ggplot2::aes(x = .data$label_x, y = .data$label_y,
                   label = .data$outcome, color = .data$outcome),
      hjust = 0,
      size = 3.5,
      fontface = "bold",
      show.legend = FALSE
    ) +
    # Remove legend since we have direct labels
    ggplot2::theme(legend.position = "none") +
    # Expand x-axis to make room for labels
    ggplot2::coord_cartesian(
      xlim = c(min(plot_data$event_time) - 0.5,
               max_event + x_offset + max(nchar(outcome_names)) * 0.15 + 0.5),
      clip = "off"
    )

  return(p)
}


#' Nudge overlapping labels vertically
#' @noRd
.nudge_overlapping_labels <- function(label_data, min_gap = 0.08) {

  # Start with estimate as label position
  label_data[, label_y := estimate]

  if (nrow(label_data) <= 1) {
    return(label_data)
  }

  # Sort by y position
  data.table::setorder(label_data, label_y)

  # Get y range for scaling
  y_range <- diff(range(label_data$estimate))
  if (y_range == 0) y_range <- 1

  # Minimum gap as fraction of y range
  min_gap_abs <- min_gap * y_range

  # Iteratively nudge overlapping labels
  for (i in 2:nrow(label_data)) {
    gap <- label_data$label_y[i] - label_data$label_y[i - 1]
    if (gap < min_gap_abs) {
      # Nudge this label up
      label_data$label_y[i] <- label_data$label_y[i - 1] + min_gap_abs
    }
  }

  return(label_data)
}


#' Compute Q-Weighted Mean Outcome Levels by Event Time
#'
#' Computes Q-weighted mean outcomes separately for treatment and control
#' groups at each event time. This is useful for visualizing the level of
#' an outcome variable across the event window, rather than regression
#' coefficients.
#'
#' @param stack_data A data.table from \code{\link{build_stack}}.
#' @param outcome_var Character. Name of the outcome variable column.
#' @param weight_var Character. Name of the weight column to use.
#'   Default is \code{"q_weight"} (from \code{\link{build_stack}}).
#'   Use \code{"q_weight_ps"} for propensity-score-adjusted weights
#'   from \code{\link{add_pscore_weights}}.
#' @param by_group Logical. If TRUE, compute the means separately for each
#'   timing group (sub-experiment); the result is long in \code{sub_exp}
#'   with a \code{group_weight} column carrying each cohort's aggregation
#'   weight (treated Q-weight share).
#'
#' @return A \code{data.table} in wide format with one row per event time
#'   and three columns:
#'   \describe{
#'     \item{event_time}{Integer. The event time period.}
#'     \item{treat_mean_\emph{outcome}}{Numeric. Q-weighted mean of the outcome
#'       for the treatment group.}
#'     \item{control_mean_\emph{outcome}}{Numeric. Q-weighted mean of the outcome
#'       for the control group.}
#'   }
#'   Column names include the outcome variable name (e.g.,
#'   \code{treat_mean_uninsured}, \code{control_mean_uninsured}) so that
#'   results from multiple outcomes can be merged without ambiguity.
#'
#' @examples
#' library(data.table)
#'
#' # Create example data with a treatment effect
#' set.seed(42)
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   outcome = rnorm(200)
#' )
#' # Add a treatment effect for post-treatment periods
#' dt[!is.na(adopt_year) & year >= adopt_year, outcome := outcome + 2]
#'
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#'
#' # Get weighted means
#' levels <- stack_levels(stack, "outcome")
#' print(levels)
#'
#' @seealso \code{\link{stack_plot_levels}} for plotting level outcomes,
#'   \code{\link{build_stack}} for creating the stacked dataset,
#'   \code{\link{stack_coefs}} for extracting regression coefficients.
#'
#' @export
stack_levels <- function(stack_data, outcome_var, weight_var = "q_weight",
                         by_group = FALSE) {

  # DuckDB-backed stacks: one grouped query, only the means come back
  if (inherits(stack_data, "stack_duck")) {
    return(.stack_levels_duck(stack_data, outcome_var, weight_var,
                              by_group = by_group))
  }

  # Per-timing-group means: same computation within each sub-experiment,
  # plus each cohort's aggregation weight (treated Q-weight share)
  if (by_group) {
    gw <- .group_weights(data.table::as.data.table(stack_data))
    parts <- lapply(gw$sub_exp, function(g) {
      out <- stack_levels(stack_data[sub_exp == g], outcome_var, weight_var)
      data.table::setnames(out,
        c(paste0("treat_mean_", outcome_var), paste0("control_mean_", outcome_var)),
        c("treat_mean", "control_mean"), skip_absent = TRUE)
      out[, sub_exp := g]
      out
    })
    res <- data.table::rbindlist(parts, use.names = TRUE)
    res <- merge(res, gw, by = "sub_exp")
    data.table::setnames(res, "weight", "group_weight")
    data.table::setcolorder(res, c("sub_exp", "group_weight", "event_time"))
    data.table::setorder(res, sub_exp, event_time)
    return(res[])
  }

  # Validate inputs
  if (!data.table::is.data.table(stack_data)) {
    stop("'stack_data' must be a data.table from build_stack()", call. = FALSE)
  }

  required_cols <- c("event_time", "treat", weight_var)
  missing_cols <- setdiff(required_cols, names(stack_data))
  if (length(missing_cols) > 0) {
    stop(sprintf("Required column(s) not found in stack_data: %s",
                 paste(missing_cols, collapse = ", ")),
         call. = FALSE)
  }

  if (!outcome_var %in% names(stack_data)) {
    stop(sprintf("Outcome variable '%s' not found in stack_data", outcome_var),
         call. = FALSE)
  }

  if (!is.numeric(stack_data[[outcome_var]])) {
    stop(sprintf("Outcome variable '%s' must be numeric", outcome_var),
         call. = FALSE)
  }

  # Compute Q-weighted means by event_time and treat
  means_long <- stack_data[, .(
    mean_outcome = stats::weighted.mean(
      get(outcome_var), w = get(weight_var), na.rm = TRUE
    )
  ), by = .(event_time, treat)]

  # Pivot to wide format: one row per event_time
  treat_col <- paste0("treat_mean_", outcome_var)
  control_col <- paste0("control_mean_", outcome_var)

  treat_means <- means_long[treat == 1L, .(event_time, mean_outcome)]
  control_means <- means_long[treat == 0L, .(event_time, mean_outcome)]

  data.table::setnames(treat_means, "mean_outcome", treat_col)
  data.table::setnames(control_means, "mean_outcome", control_col)

  result <- merge(treat_means, control_means, by = "event_time", all = TRUE)
  data.table::setorder(result, event_time)

  return(result)
}


#' Plot Q-Weighted Mean Outcome Levels by Event Time
#'
#' Creates a plot showing the Q-weighted mean outcome for treatment and
#' control groups at each event time. This visualizes the level of the
#' outcome across the event window, complementing the coefficient-based
#' event study plot from \code{\link{stack_plot}}.
#'
#' @param stack_data A data.table from \code{\link{build_stack}}.
#' @param outcome_var Character. Name of the outcome variable column.
#' @param weight_var Character. Name of the weight column to use.
#'   Default is \code{"q_weight"}. Use \code{"q_weight_ps"} for
#'   propensity-score-adjusted weights.
#' @param by_group Logical. If TRUE, compute/plot the Q-weighted means
#'   separately for each timing group (sub-experiment), with each cohort's
#'   aggregation weight attached.
#' @param combine Character: \code{"facet"} (default) one panel per cohort
#'   with the weight in the label; \code{"overlay"} all cohorts in one
#'   panel, colored by cohort, point size showing the weight.
#' @param xlab Character. Label for the x-axis. Default is \code{"Event Time"}.
#' @param ylab Character. Label for the y-axis. Default is the outcome
#'   variable name.
#' @param title Character or NULL. Plot title. Default is NULL (no title).
#' @param treat_color Character. Color for the treatment group line.
#'   Default is \code{"deeppink"}.
#' @param control_color Character. Color for the control group line.
#'   Default is \code{"navy"}.
#' @param treat_label Character. Label for the treatment group.
#'   Default is \code{"Treatment"}.
#' @param control_label Character. Label for the control group.
#'   Default is \code{"Control"}.
#' @param point_size Numeric. Size of points. Default is 5.
#' @param line_width Numeric. Width of lines. Default is 1.8.
#'
#' @return A \code{ggplot2} object if \pkg{ggplot2} is available. If not,
#'   creates a base R plot and returns NULL invisibly. In both cases, the
#'   computed means data.table (from \code{\link{stack_levels}}) is attached
#'   as a \code{"levels_data"} attribute.
#'
#' @details
#' This function computes the Q-weighted mean of the outcome variable
#' separately for treated and control observations at each event time,
#' then plots both series. The Q-weights ensure that the means reflect
#' the same target estimand as the stacked regression.
#'
#' Treatment and control groups are labeled directly on the plot (at the
#' rightmost point) rather than using a legend.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#'
#' # Create example data
#' set.seed(42)
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   outcome = rnorm(200)
#' )
#' dt[!is.na(adopt_year) & year >= adopt_year, outcome := outcome + 2]
#'
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#'
#' # Plot level outcomes
#' stack_plot_levels(stack, "outcome", ylab = "Mean Outcome")
#'
#' # Access the underlying data
#' p <- stack_plot_levels(stack, "outcome")
#' attr(p, "levels_data")
#' }
#'
#' @seealso \code{\link{stack_levels}} for extracting the means without plotting,
#'   \code{\link{stack_plot}} for event study coefficient plots,
#'   \code{\link{build_stack}} for creating the stacked dataset.
#'
#' @export
stack_plot_levels <- function(stack_data,
                              outcome_var,
                              weight_var = "q_weight",
                              by_group = FALSE,
                              combine = c("facet", "overlay"),
                              xlab = "Event Time",
                              ylab = NULL,
                              title = NULL,
                              treat_color = "#E64173",
                              control_color = "grey40",
                              treat_label = "Treatment",
                              control_label = "Control",
                              point_size = 5,
                              line_width = 1.8) {

  # Per-timing-group display: facet (default) or overlay the cohorts,
  # with the cohort aggregation weight in the panel label / point size
  if (by_group) {
    levels_long <- stack_levels(stack_data, outcome_var, weight_var,
                                by_group = TRUE)
    return(.stack_plot_levels_groups(levels_long, outcome_var,
                                     combine = combine, title = title))
  }

  # Compute levels (validates inputs internally)
  levels_data <- stack_levels(stack_data, outcome_var, weight_var)

  # Default y-axis label is the outcome variable name
  if (is.null(ylab)) {
    ylab <- outcome_var
  }

  # Build long-format data for plotting
  treat_col <- paste0("treat_mean_", outcome_var)
  control_col <- paste0("control_mean_", outcome_var)

  plot_dt <- data.table::data.table(
    event_time = rep(levels_data$event_time, 2L),
    mean_outcome = c(levels_data[[treat_col]], levels_data[[control_col]]),
    group = rep(c(treat_label, control_label), each = nrow(levels_data))
  )

  has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)

  if (has_ggplot2) {
    p <- .stack_plot_levels_ggplot(
      plot_dt, levels_data, xlab, ylab, title,
      treat_color, control_color, treat_label, control_label,
      point_size, line_width
    )
    attr(p, "levels_data") <- levels_data
    return(p)
  } else {
    message("Package 'ggplot2' not available. Using base R graphics.",
            "\nInstall ggplot2 for better plots: install.packages('ggplot2')")
    .stack_plot_levels_base(
      plot_dt, xlab, ylab, title,
      treat_color, control_color, treat_label, control_label,
      point_size, line_width
    )
    result <- invisible(NULL)
    attr(result, "levels_data") <- levels_data
    return(result)
  }
}


#' Create level outcome plot with ggplot2
#' @noRd
.stack_plot_levels_ggplot <- function(plot_dt, levels_data,
                                      xlab, ylab, title,
                                      treat_color, control_color,
                                      treat_label, control_label,
                                      point_size, line_width) {

  # Integer x-axis breaks
  x_breaks <- .compute_integer_breaks(plot_dt$event_time)

  # Direct labels at rightmost point
  label_data <- plot_dt[event_time == max(event_time)]

  # Color mapping
  color_values <- stats::setNames(
    c(treat_color, control_color),
    c(treat_label, control_label)
  )

  p <- ggplot2::ggplot(plot_dt,
                       ggplot2::aes(x = .data$event_time,
                                    y = .data$mean_outcome,
                                    color = .data$group)) +
    ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed",
                        color = "grey60") +
    ggplot2::geom_line(linewidth = line_width) +
    ggplot2::geom_point(size = point_size) +
    ggplot2::geom_text(
      data = label_data,
      ggplot2::aes(label = .data$group),
      hjust = -0.25, vjust = 0.5, size = 5, show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = color_values) +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      expand = ggplot2::expansion(mult = c(0.02, 0.15))
    ) +
    ggplot2::labs(x = xlab, y = ylab, title = title) +
    .stacked_theme() +
    ggplot2::theme(legend.position = "none")

  return(p)
}


#' Create level outcome plot with base R
#' @noRd
.stack_plot_levels_base <- function(plot_dt, xlab, ylab, title,
                                    treat_color, control_color,
                                    treat_label, control_label,
                                    point_size, line_width) {

  treat_dt <- plot_dt[group == treat_label]
  control_dt <- plot_dt[group == control_label]

  data.table::setorder(treat_dt, event_time)
  data.table::setorder(control_dt, event_time)

  ylim <- range(plot_dt$mean_outcome, na.rm = TRUE)
  xlim <- range(plot_dt$event_time)
  x_breaks <- .compute_integer_breaks(plot_dt$event_time)

  graphics::plot(
    NULL, xlim = xlim, ylim = ylim,
    xlab = xlab, ylab = ylab, main = title,
    xaxt = "n"
  )
  graphics::axis(1, at = x_breaks)

  # Vertical line at treatment onset
  graphics::abline(v = -0.5, lty = 3, col = "gray60")

  # Treatment group
  graphics::lines(treat_dt$event_time, treat_dt$mean_outcome,
                  col = treat_color, lwd = line_width * 2)
  graphics::points(treat_dt$event_time, treat_dt$mean_outcome,
                   col = treat_color, pch = 19, cex = point_size / 3)

  # Control group
  graphics::lines(control_dt$event_time, control_dt$mean_outcome,
                  col = control_color, lwd = line_width * 2)
  graphics::points(control_dt$event_time, control_dt$mean_outcome,
                   col = control_color, pch = 19, cex = point_size / 3)

  # Direct labels at rightmost point
  max_et <- max(plot_dt$event_time)
  graphics::text(
    x = max_et + 0.3,
    y = treat_dt[event_time == max_et, mean_outcome],
    labels = treat_label, col = treat_color, adj = c(0, 0.5), cex = 1.1
  )
  graphics::text(
    x = max_et + 0.3,
    y = control_dt[event_time == max_et, mean_outcome],
    labels = control_label, col = control_color, adj = c(0, 0.5), cex = 1.1
  )

  invisible(NULL)
}
