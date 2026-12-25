#' Add grouped treated/control/total sums used by the Q-weight formulas
#'
#' Every Q-weight variant (panel/RCS, with/without survey weights, with/without
#' IPW or population weights) needs sums of an effective row weight over
#' treated and control rows at some grouping level. This helper centralizes
#' that computation so the variants only differ in which columns and grouping
#' levels they request.
#'
#' @param dt data.table with a 0/1 `treat` column; modified by reference.
#' @param wcols NULL for unweighted counts, or a character vector of column
#'   names whose row-wise product is the effective weight.
#' @param by Grouping columns (character vector) or NULL for stack level.
#' @param out_treat,out_control,out_total Names of columns to create; any of
#'   them may be NULL to skip that sum.
#' @noRd
.add_tc_counts <- function(dt, wcols = NULL, by = NULL,
                           out_treat = NULL, out_control = NULL,
                           out_total = NULL) {
  if (is.null(wcols)) {
    if (!is.null(out_treat))   dt[, (out_treat)   := sum(treat), by = by]
    if (!is.null(out_control)) dt[, (out_control) := sum(1L - treat), by = by]
    if (!is.null(out_total))   dt[, (out_total)   := .N, by = by]
  } else {
    w_tmp <- ".qw_row_weight"
    dt[, (w_tmp) := Reduce(`*`, mget(wcols))]
    if (!is.null(out_treat))   dt[, (out_treat)   := sum(treat * get(w_tmp)), by = by]
    if (!is.null(out_control)) dt[, (out_control) := sum((1L - treat) * get(w_tmp)), by = by]
    if (!is.null(out_total))   dt[, (out_total)   := sum(get(w_tmp)), by = by]
    dt[, (w_tmp) := NULL]
  }
  invisible(dt)
}
