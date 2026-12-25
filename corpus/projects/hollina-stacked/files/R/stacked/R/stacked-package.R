#' stacked: Stacked Difference-in-Differences Estimation
#'
#' Implements the stacked difference-in-differences method for causal inference
#' with staggered treatment adoption, as described in Wing, Hollingsworth, and
#' Freedman (2024).
#'
#' @section Main Functions:
#' \describe{
#'   \item{\code{\link{build_stack}}}{Create stacked dataset with Q-weights}
#'   \item{\code{\link{stackreg}}}{Fit weighted event study regressions}
#'   \item{\code{\link{stack_plot}}}{Create event study coefficient plots}
#'   \item{\code{\link{stack_plot_levels}}}{Plot Q-weighted mean outcome levels}
#'   \item{\code{\link{kappa_trade_offs}}}{Explore kappa parameter choices}
#' }
#'
#' @section Workflow:
#' The typical workflow is:
#' \enumerate{
#'   \item Use \code{\link{kappa_trade_offs}} to explore how different
#'     kappa values affect sample composition
#'   \item Use \code{\link{build_stack}} to create the stacked dataset
#'   \item Either use \code{\link{stackreg}} for convenience, or use the
#'     stacked data with your preferred regression package
#'   \item Visualize results with \code{\link{stack_plot}}
#' }
#'
#' @section Worked example (why Q-weights matter):
#' The bundled \code{\link{signflip}} dataset is a miniature version of the
#' package's interactive shiny app (\code{\link{runInteractiveExample}}): a
#' deterministic panel where naive stacking gets the \emph{sign} of the
#' treatment effect wrong and the Q-weighted estimator recovers it exactly.
#' Twelve units, six years, no noise:
#' \itemize{
#'   \item 2 "early" units adopt in year 4 (three post periods), effect -20
#'   \item 8 "late" units adopt in year 5 (two post periods), effect +8
#'   \item 2 never-treated units
#' }
#' The treated-unit-weighted target is
#' \code{(2*(-20) + 8*8) / 10 = +2.4}. Pooled OLS on the stack without
#' Q-weights overweights the small early cohort (its sub-experiment has many
#' controls, hence a large treatment-variance share) and lands on the wrong
#' side of zero:
#' \preformatted{
#'                                       estimate
#'   expected (treated-unit weighted)       +2.40
#'   stacked (Q-weights)                   +2.40   exact, flat pre-trends
#'   naive stacked TWFE (no weights)        -2.77   wrong sign
#' }
#' The event study from \code{stackreg()} + \code{stack_plot()} looks like:
#' \preformatted{
#'      4 |
#'        |                        expected = +2.4
#'      2 | .  .  .  .  .  .  .  .  .  x  .  .  x     x  Q-weights
#'        |                          |
#'      0 +------x---------x---------|------------------
#'        |    (pre-trends exactly 0)|(adoption)
#'     -2 |                          |
#'        | .  .  .  .  .  .  .  .  .  o  .  .  o     o  naive TWFE
#'     -4 |
#'        +------+---------+---------+------------+-----
#'              -2        -1         0            1
#'                             event time
#' }
#' Run the full walkthrough with \code{example(stacked)} or step through the
#' Examples section below; each command mirrors one panel of the shiny app.
#'
#' @examples
#' library(data.table)
#' data(signflip)
#'
#' # 1. kappa_trade_offs(): the late cohort has only two post periods, so
#' #    kappa_post = 2 silently drops it -- the table makes that visible
#' #    (n_sub_exp falls from 2 to 1)
#' kappa_trade_offs(signflip, "year", "id", "adopt_year",
#'                  kappa_pre_range = 1:2, kappa_post_range = 1:2)
#'
#' # 2. build_stack(): both cohorts feasible with kappa_pre = 2, kappa_post = 1
#' stack <- build_stack(signflip, "year", "id", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 1)
#'
#' # 3. stack_levels(): treated mean jumps 6.0 -> 8.4 (+2.4), control flat at 8
#' stack_levels(stack, "outcome")
#'
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   # 4. stackreg(): Q-weighted event study recovers +2.4 exactly
#'   model <- stackreg(stack, "outcome", cluster_var = "id")
#'   stack_coefs(model)
#'   attr(model, "avg_post_att")$estimate   # +2.4
#'
#'   # 5. the naive comparison (what the shiny app calls "stacked TWFE"):
#'   #    same stack, no Q-weights -- wrong sign
#'   stack[, stack_treated := treat * post]
#'   naive <- fixest::feols(outcome ~ stack_treated | id^sub_exp + year^sub_exp,
#'                          data = stack, cluster = ~id)
#'   coef(naive)   # -2.769
#'
#'   # 6. plot it
#'   if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     stack_plot(model, title = "Sign flip: Q-weights recover +2.4")
#'   }
#'
#'   # 7. decompose by timing group: the early cohort's ATT is -20 with
#'   #    weight 0.2, the late cohort's +8 with weight 0.8, and
#'   #    0.2*(-20) + 0.8*8 = +2.4 -- the pooled estimate, exactly
#'   groups <- stackreg(stack, "outcome", cluster_var = "id", by_group = TRUE)
#'   groups                       # cohort table + aggregation identity
#'   stack_coefs(groups)          # tidy per-cohort coefficients
#'   if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     stack_plot(groups)                      # overlaid, point size = weight
#'     stack_plot(groups, combine = "facet")   # one panel per cohort
#'   }
#' }
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper.
#'
#' @docType package
#' @name stacked-package
#' @aliases stacked
#' @import data.table
"_PACKAGE"

# Declare global variables used in data.table operations to avoid
# R CMD check NOTEs about "no visible binding for global variable"
utils::globalVariables(c(
  # data.table special symbols
  ".", ":=",
  # ggplot2 .data pronoun
  ".data",
  # Variables created in build_stack
  "sub_exp", "event_time", "treat", "post", "q_weight",
  # Variables created in stackreg
  "event_time_f",
  # Intermediate variables for weight computation (panel)
  "stack_treat_n", "stack_control_n", "stack_total_n",
  "sub_treat_n", "sub_control_n", "sub_total_n",
  "sub_treat_share", "sub_control_share", "sub_numerator_share",
  "stack_treat_pop", "sub_treat_pop",
  # Variables for pop_constant, pop_total_periods, and pop_period_specific
  "stack_eff_treat", "stack_eff_control",
  "sub_eff_treat", "sub_eff_control",
  "sub_eff_treat_share", "sub_eff_control_share",
  "pop_ti",
  # Repeated cross-section weight variables (data_type = "repeated_cross_section")
  "stack_rcs_treat_n", "stack_rcs_control_n", "stack_rcs_total_n",
  "sub_rcs_treat_n", "sub_rcs_control_n", "sub_rcs_total_n",
  "stack_rcs_treat_ne", "stack_rcs_control_ne",
  "sub_rcs_treat_ne", "sub_rcs_control_ne",
  "sub_rcs_numerator_share",
  "sub_rcs_etime_treat_share", "sub_rcs_etime_control_share",
  "stack_rcs_treat_pop", "sub_rcs_treat_pop",
  # For kappa_trade_offs
  "kappa_pre", "kappa_post", "n_sub_exp", "n_treated", "n_control",
  "n_obs", "adoption_times_str",
  # For add_pscore_weights (panel)
  "ipw_weight",
  "stack_ipw_treat_n", "stack_ipw_control_n",
  "sub_ipw_treat_n", "sub_ipw_control_n",
  "sub_ipw_treat_share", "sub_ipw_control_share",
  # For add_pscore_weights (micro)
  "combined_weight",
  "stack_cw_treat_n", "stack_cw_control_n",
  "sub_cw_treat_n", "sub_cw_control_n",
  "stack_cw_treat_ne", "stack_cw_control_ne",
  "sub_cw_treat_ne", "sub_cw_control_ne",
  "sub_cw_numerator_share",
  "sub_cw_etime_treat_share", "sub_cw_etime_control_share",
  # For stack_plot_compare
  "outcome", "label_x", "label_y",
  # For stack_plot_levels / stack_levels
  "mean_outcome", "group",
  # For stack_plot label nudging
  "estimate",
  # For the duck = TRUE backend
  "focal", "n_treat", "n_ctrl", "i.n_obs", "i.n_unidentified_sub_exp",
  "cell_w", "cell_wy", "cell_wy2", "cell_n", "cell_ybar",
  # For by-group (per-timing-group) estimation and display
  "weight", "cohort", "panel_lab", "group_weight", "series",
  "treat_mean", "control_mean", "att", "se", "ci_lower", "ci_upper",
  # For stack_summary (timing-group summary table)
  "m_treated", "m_control", "n_treated_units", "n_control_units",
  "n_unidentified_sub_exp", "n_times", "n_valid_sub_exp", "n_dropped_sub_exp",
  "n_treated_obs", "mass", "valid", "obs_share", "treated_obs_share",
  "w_precision", "w_corrective", "w_diff", "p_value", "w_base"
))
