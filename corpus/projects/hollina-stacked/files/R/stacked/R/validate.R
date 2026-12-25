# Input validation helper functions for stacked
# These are internal functions (not exported)

#' Validate that required columns exist in data
#' @noRd
.validate_columns <- function(data, required_cols, arg_names = NULL) {
  if (is.null(arg_names)) {
    arg_names <- required_cols
  }

  missing <- required_cols[!required_cols %in% names(data)]

  if (length(missing) > 0) {
    missing_args <- arg_names[!required_cols %in% names(data)]
    stop(
      sprintf(
        "Column(s) not found in data: %s\nAvailable columns: %s",
        paste(sprintf("'%s' (%s)", missing, missing_args), collapse = ", "),
        paste(names(data), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Validate that a column is numeric
#' @noRd
.validate_numeric <- function(data, col_name, arg_name, allow_na = TRUE) {
  x <- data[[col_name]]

  if (!is.numeric(x)) {
    stop(
      sprintf(
        "'%s' (%s) must be numeric, but got %s",
        col_name, arg_name, class(x)[1]
      ),
      call. = FALSE
    )
  }

  if (!allow_na && anyNA(x)) {
    stop(
      sprintf("'%s' (%s) contains NA values", col_name, arg_name),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Validate that a column is numeric or Date/POSIXt (for time variables)
#' @noRd
.validate_time_var <- function(data, col_name, arg_name, allow_na = TRUE) {
  x <- data[[col_name]]

  # Check if numeric, Date, or POSIXt
  is_valid <- is.numeric(x) || inherits(x, "Date") || inherits(x, "POSIXt")

  if (!is_valid) {
    stop(
      sprintf(
        "'%s' (%s) must be numeric, Date, or POSIXt, but got %s",
        col_name, arg_name, class(x)[1]
      ),
      call. = FALSE
    )
  }

  if (!allow_na && anyNA(x)) {
    stop(
      sprintf("'%s' (%s) contains NA values", col_name, arg_name),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Normalize time variables to numeric for internal calculations
#' Converts Date to days since 1970-01-01, POSIXt to days since 1970-01-01
#' @noRd
.normalize_time_var <- function(dt, var_name) {
  x <- dt[[var_name]]

  # If already numeric, nothing to do
  if (is.numeric(x)) {
    return(invisible(dt))
  }

  # Convert Date to numeric (days since 1970-01-01)
  if (inherits(x, "Date")) {
    dt[, (var_name) := as.numeric(get(var_name))]
    return(invisible(dt))
  }

  # Convert POSIXt to numeric days (POSIXt gives seconds, divide by 86400)
  if (inherits(x, "POSIXt")) {
    dt[, (var_name) := as.numeric(get(var_name)) / 86400]
    return(invisible(dt))
  }

  invisible(dt)
}

#' Validate kappa parameters
#' @noRd
.validate_kappa <- function(kappa_pre, kappa_post) {
  if (!is.numeric(kappa_pre) || length(kappa_pre) != 1 || kappa_pre < 0 ||
      kappa_pre != as.integer(kappa_pre)) {
    stop("'kappa_pre' must be a non-negative integer", call. = FALSE)
  }

  if (!is.numeric(kappa_post) || length(kappa_post) != 1 || kappa_post < 0 ||
      kappa_post != as.integer(kappa_post)) {
    stop("'kappa_post' must be a non-negative integer", call. = FALSE)
  }

  invisible(TRUE)
}

#' Validate control_type argument
#' @noRd
.validate_control_type <- function(control_type) {
  valid_types <- c("both", "never_treated", "not_yet_treated")

  if (length(control_type) != 1 || !control_type %in% valid_types) {
    stop(
      sprintf(
        "'control_type' must be one of: %s",
        paste(sprintf("'%s'", valid_types), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Validate nyt_horizon argument
#' @noRd
.validate_nyt_horizon <- function(nyt_horizon, control_type) {
  if (is.null(nyt_horizon)) return(invisible(TRUE))

  if (!is.numeric(nyt_horizon) || length(nyt_horizon) != 1 ||
      is.na(nyt_horizon) || nyt_horizon < 1 ||
      nyt_horizon != as.integer(nyt_horizon)) {
    stop("'nyt_horizon' must be a positive integer (>= 1) or NULL", call. = FALSE)
  }

  if (control_type == "never_treated") {
    stop(
      "'nyt_horizon' cannot be used with control_type = 'never_treated' ",
      "(there are no not-yet-treated controls to restrict)",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Validate weight variable if provided
#' @noRd
.validate_weights <- function(data, weight_var) {
  if (is.null(weight_var)) {
    return(invisible(TRUE))
  }

  if (!weight_var %in% names(data)) {
    stop(
      sprintf(
        "Weight variable '%s' not found in data.\nAvailable columns: %s",
        weight_var, paste(names(data), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  w <- data[[weight_var]]

  if (!is.numeric(w)) {
    stop(
      sprintf("Weight variable '%s' must be numeric, but got %s",
              weight_var, class(w)[1]),
      call. = FALSE
    )
  }

  if (any(w <= 0, na.rm = TRUE)) {
    stop(
      sprintf("Weight variable '%s' must contain only positive values", weight_var),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Validate data_type argument
#' @noRd
.validate_data_type <- function(data_type) {
  valid_types <- c("panel", "repeated_cross_section")

  if (length(data_type) != 1 || !data_type %in% valid_types) {
    stop(
      sprintf(
        "'data_type' must be one of: %s",
        paste(sprintf("'%s'", valid_types), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Full validation for build_stack inputs
#' @noRd
.validate_build_stack_inputs <- function(data, time_var, unit_var, adopt_var,
                                          kappa_pre, kappa_post, control_type,
                                          weight_var, nyt_horizon = NULL) {
  # Check data is data.frame-like

if (!inherits(data, "data.frame")) {
    stop("'data' must be a data.frame or data.table", call. = FALSE)
  }

  # Check required columns exist
  .validate_columns(
    data,
    c(time_var, unit_var, adopt_var),
    c("time_var", "unit_var", "adopt_var")
  )

  # Check time_var is numeric, Date, or POSIXt
  .validate_time_var(data, time_var, "time_var", allow_na = FALSE)

  # Check adopt_var is numeric, Date, or POSIXt (NA allowed for never-treated)
  .validate_time_var(data, adopt_var, "adopt_var", allow_na = TRUE)

  # Check kappa parameters
  .validate_kappa(kappa_pre, kappa_post)

  # Check control_type
  .validate_control_type(control_type)

  # Check nyt_horizon
  .validate_nyt_horizon(nyt_horizon, control_type)

  # Check weight variable if provided
  .validate_weights(data, weight_var)

  invisible(TRUE)
}
