## Per-timing-group (adoption cohort) estimation and display.
##
## stackreg(..., by_group = TRUE) fits the requested model separately within
## each sub-experiment and returns a "stackreg_groups" object carrying the
## per-cohort fits, the pooled fit, and each cohort's aggregation weight
## (its share of total treated Q-weight -- the WHF aggregation weight, so
## pooled ATT = sum over cohorts of weight * cohort ATT).
## stack_plot()/stack_coefs()/stack_levels() understand the object.

#' @noRd
.group_weights <- function(stack_data) {
  w <- stack_data[treat == 1, .(weight = sum(q_weight)), by = sub_exp]
  w[, weight := weight / sum(weight)]
  data.table::setorder(w, sub_exp)
  w[]
}

#' @noRd
.stackreg_by_group <- function(stack_data, outcome_var, cluster_var,
                               ref_period, covariates, model, fe,
                               unit_var, time_var) {
  weights_dt <- .group_weights(stack_data)
  groups <- weights_dt$sub_exp

  fit_one <- function(dat) {
    stackreg(dat, outcome_var, cluster_var = cluster_var,
             ref_period = ref_period, covariates = covariates,
             model = model, fe = fe,
             unit_var = unit_var, time_var = time_var)
  }

  models <- lapply(groups, function(g) fit_one(stack_data[sub_exp == g]))
  names(models) <- as.character(groups)
  pooled <- fit_one(stack_data)

  structure(
    list(models = models, pooled = pooled, weights = weights_dt,
         model_type = model, ref_period = ref_period,
         outcome_var = outcome_var),
    class = "stackreg_groups"
  )
}

#' @export
print.stackreg_groups <- function(x, ...) {
  cat(sprintf("<stackreg_groups> %s by timing group (%d cohorts)\n\n",
              ifelse(x$model_type == "att", "ATT", "event study"),
              nrow(x$weights)))
  tab <- data.table::as.data.table(as.data.frame(x$weights))
  tab[, att := vapply(as.character(sub_exp), function(g) {
    attr(x$models[[g]], "avg_post_att")$estimate
  }, numeric(1))]
  tab[, se := vapply(as.character(sub_exp), function(g) {
    attr(x$models[[g]], "avg_post_att")$se
  }, numeric(1))]
  data.table::setcolorder(tab, c("sub_exp", "att", "se", "weight"))
  print(tab, digits = 6)
  pooled_att <- attr(x$pooled, "avg_post_att")
  cat(sprintf("\npooled: %.6g (se %.6g);  weighted sum of cohort ATTs: %.6g\n",
              pooled_att$estimate, pooled_att$se,
              sum(tab$weight * tab$att)))
  invisible(x)
}

#' Tidy per-group coefficients (rbind of stack_coefs with sub_exp + weight)
#' @noRd
.stack_coefs_groups <- function(x, conf_level = 0.95) {
  out <- data.table::rbindlist(lapply(names(x$models), function(g) {
    if (x$model_type == "att") {
      a <- attr(x$models[[g]], "avg_post_att")
      dt <- data.table::data.table(
        event_time = NA_integer_, estimate = a$estimate, se = a$se,
        ci_lower = a$ci_lower, ci_upper = a$ci_upper
      )
    } else {
      dt <- data.table::as.data.table(
        as.data.frame(stack_coefs(x$models[[g]], conf_level = conf_level))
      )
    }
    dt[, sub_exp := as.numeric(g)]
    dt
  }), use.names = TRUE)
  out <- merge(out, x$weights, by = "sub_exp")
  data.table::setcolorder(out, c("sub_exp", "weight"))
  out[]
}

## ---- plotting ----------------------------------------------------------------

#' @noRd
.stack_plot_groups <- function(x, combine = c("overlay", "facet"),
                               include_overall = TRUE,
                               title = NULL, xlab = NULL, ylab = "Estimate",
                               conf_level = 0.95) {
  combine <- match.arg(combine)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("by-group plots require ggplot2; install it with install.packages('ggplot2')",
         call. = FALSE)
  }
  cf <- data.table::as.data.table(
    as.data.frame(.stack_coefs_groups(x, conf_level = conf_level))
  )
  cf[, cohort := factor(sub_exp)]
  cf[, panel_lab := sprintf("Cohort %s (weight %.2f)", sub_exp, weight)]

  if (x$model_type == "att") {
    return(.stack_plot_groups_att(x, cf, title, xlab, ylab))
  }

  if (is.null(title)) title <- "Event study by timing group"
  if (is.null(xlab)) xlab <- "Event time"

  if (combine == "overlay") {
    p <- ggplot2::ggplot(
      cf, ggplot2::aes(x = event_time, y = estimate, color = cohort)
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                          color = "grey60") +
      ggplot2::geom_linerange(
        ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
        position = ggplot2::position_dodge(width = 0.4),
        na.rm = TRUE
      ) +
      ggplot2::geom_point(
        ggplot2::aes(size = weight),
        position = ggplot2::position_dodge(width = 0.4)
      ) +
      # area (not radius) proportional to weight; floor keeps small
      # cohorts visible
      ggplot2::scale_size_area(max_size = 6, limits = c(0, 1),
                               name = "Cohort weight") +
      ggplot2::labs(title = title, x = xlab, y = ylab, color = "Cohort")
    if (include_overall) {
      overall <- stack_coefs(x$pooled, conf_level = conf_level)
      p <- p +
        ggplot2::geom_line(
          data = overall,
          ggplot2::aes(x = event_time, y = estimate),
          inherit.aes = FALSE, color = "black", linewidth = 0.9
        ) +
        ggplot2::geom_point(
          data = overall,
          ggplot2::aes(x = event_time, y = estimate),
          inherit.aes = FALSE, color = "black", size = 1.8
        )
    }
  } else {
    p <- ggplot2::ggplot(
      cf, ggplot2::aes(x = event_time, y = estimate)
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                          color = "grey60") +
      ggplot2::geom_linerange(
        ggplot2::aes(ymin = ci_lower, ymax = ci_upper), na.rm = TRUE
      ) +
      ggplot2::geom_point(size = 2) +
      ggplot2::facet_wrap(~panel_lab) +
      ggplot2::labs(title = title, x = xlab, y = ylab)
  }
  p + .stacked_theme()
}

#' Cohort ATT coefplot: x = adoption time, y = ATT, size = weight,
#' dashed line at the pooled ATT
#' @noRd
.stack_plot_groups_att <- function(x, cf, title, xlab, ylab) {
  if (is.null(title)) title <- "ATT by timing group"
  if (is.null(xlab)) xlab <- "Timing group (adoption time)"
  pooled_att <- attr(x$pooled, "avg_post_att")

  ggplot2::ggplot(cf, ggplot2::aes(x = sub_exp, y = estimate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted",
                        color = "grey70") +
    ggplot2::geom_hline(yintercept = pooled_att$estimate,
                        linetype = "dashed", color = "black") +
    ggplot2::annotate(
      "text", x = -Inf, y = pooled_att$estimate,
      label = sprintf(" pooled = %.3g", pooled_att$estimate),
      hjust = 0, vjust = -0.5, size = 3.2
    ) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = ci_lower, ymax = ci_upper), na.rm = TRUE
    ) +
    ggplot2::geom_point(ggplot2::aes(size = weight), color = "#E64173") +
    ggplot2::scale_size_area(max_size = 8, limits = c(0, 1),
                             name = "Cohort weight") +
    ggplot2::scale_x_continuous(breaks = cf$sub_exp) +
    ggplot2::labs(title = title, x = xlab, y = ylab) +
    .stacked_theme()
}

#' @noRd
.stack_plot_levels_groups <- function(levels_long, outcome_var,
                                      combine = c("facet", "overlay"),
                                      title = NULL) {
  combine <- match.arg(combine)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("by-group plots require ggplot2", call. = FALSE)
  }
  if (is.null(title)) {
    title <- sprintf("Q-weighted mean %s by timing group", outcome_var)
  }
  ld <- data.table::as.data.table(as.data.frame(levels_long))
  ld[, cohort := factor(sub_exp)]
  ld[, panel_lab := sprintf("Cohort %s (weight %.2f)", sub_exp, group_weight)]
  long <- data.table::melt(
    ld,
    id.vars = c("sub_exp", "cohort", "panel_lab", "event_time",
                "group_weight"),
    measure.vars = c("treat_mean", "control_mean"),
    variable.name = "series", value.name = "mean_outcome"
  )
  long[, series := ifelse(series == "treat_mean", "Treatment", "Control")]

  if (combine == "facet") {
    p <- ggplot2::ggplot(
      long,
      ggplot2::aes(x = event_time, y = mean_outcome,
                   color = series, group = series)
    ) +
      ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed",
                          color = "grey70") +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_point(size = 1.8) +
      ggplot2::facet_wrap(~panel_lab) +
      ggplot2::scale_color_manual(
        values = c(Treatment = "#E64173", Control = "grey40"), name = NULL
      )
  } else {
    p <- ggplot2::ggplot(
      long,
      ggplot2::aes(x = event_time, y = mean_outcome, color = cohort,
                   linetype = series,
                   group = interaction(cohort, series))
    ) +
      ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed",
                          color = "grey70") +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_point(ggplot2::aes(size = group_weight)) +
      ggplot2::scale_size_area(max_size = 4, limits = c(0, 1),
                               name = "Cohort weight") +
      ggplot2::labs(color = "Cohort", linetype = NULL)
  }
  p +
    ggplot2::labs(title = title, x = "Event time", y = outcome_var) +
    .stacked_theme()
}
