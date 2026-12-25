# Tests for validation functions

test_that(".validate_columns catches missing columns", {
  dt <- data.table::data.table(a = 1, b = 2)

  expect_error(
    stacked:::.validate_columns(dt, c("a", "c"), c("arg_a", "arg_c")),
    "not found"
  )

  # Should not error when columns exist
  expect_silent(stacked:::.validate_columns(dt, c("a", "b"), c("arg_a", "arg_b")))
})

test_that(".validate_numeric catches non-numeric columns", {
  dt <- data.table::data.table(
    num_col = 1:5,
    char_col = letters[1:5]
  )

  expect_error(
    stacked:::.validate_numeric(dt, "char_col", "test_arg"),
    "must be numeric"
  )

  expect_silent(stacked:::.validate_numeric(dt, "num_col", "test_arg"))
})

test_that(".validate_kappa catches invalid kappa values", {
  expect_error(stacked:::.validate_kappa(-1, 2), "non-negative")
  expect_error(stacked:::.validate_kappa(2, -1), "non-negative")
  expect_error(stacked:::.validate_kappa(1.5, 2), "non-negative integer")
  expect_error(stacked:::.validate_kappa("a", 2), "non-negative")

  expect_silent(stacked:::.validate_kappa(0, 0))
  expect_silent(stacked:::.validate_kappa(3, 2))
})

test_that(".validate_control_type catches invalid types", {
  expect_error(
    stacked:::.validate_control_type("invalid"),
    "must be one of"
  )

  expect_silent(stacked:::.validate_control_type("both"))
  expect_silent(stacked:::.validate_control_type("never_treated"))
  expect_silent(stacked:::.validate_control_type("not_yet_treated"))
})

test_that(".validate_weights catches invalid weights", {
  dt <- data.table::data.table(
    good_weight = c(1, 2, 3),
    bad_weight = c(1, -2, 3),
    char_weight = c("a", "b", "c")
  )

  expect_error(
    stacked:::.validate_weights(dt, "missing"),
    "not found"
  )

  expect_error(
    stacked:::.validate_weights(dt, "bad_weight"),
    "positive"
  )

  expect_error(
    stacked:::.validate_weights(dt, "char_weight"),
    "must be numeric"
  )

  expect_silent(stacked:::.validate_weights(dt, "good_weight"))
  expect_silent(stacked:::.validate_weights(dt, NULL))
})

test_that(".validate_nyt_horizon validates correctly", {
  # NULL should pass with any control_type
  expect_silent(stacked:::.validate_nyt_horizon(NULL, "both"))
  expect_silent(stacked:::.validate_nyt_horizon(NULL, "never_treated"))
  expect_silent(stacked:::.validate_nyt_horizon(NULL, "not_yet_treated"))

  # Positive integers should pass
  expect_silent(stacked:::.validate_nyt_horizon(1, "both"))
  expect_silent(stacked:::.validate_nyt_horizon(3, "not_yet_treated"))
  expect_silent(stacked:::.validate_nyt_horizon(10, "both"))

  # Invalid values should error
  expect_error(stacked:::.validate_nyt_horizon(0, "both"), "positive integer")
  expect_error(stacked:::.validate_nyt_horizon(-1, "both"), "positive integer")
  expect_error(stacked:::.validate_nyt_horizon(1.5, "both"), "positive integer")
  expect_error(stacked:::.validate_nyt_horizon("abc", "both"), "positive integer")
  expect_error(stacked:::.validate_nyt_horizon(NA, "both"), "positive integer")

  # Cannot use with never_treated
  expect_error(
    stacked:::.validate_nyt_horizon(2, "never_treated"),
    "cannot be used with control_type = 'never_treated'"
  )
})

test_that(".validate_time_var accepts numeric, Date, and POSIXt", {
  dt <- data.table::data.table(
    num_col = 1:5,
    date_col = as.Date("2020-01-01") + 0:4,
    posix_col = as.POSIXct("2020-01-01 00:00:00") + (0:4) * 86400,
    char_col = letters[1:5]
  )

  # Should accept numeric
  expect_silent(stacked:::.validate_time_var(dt, "num_col", "test_arg"))

  # Should accept Date
  expect_silent(stacked:::.validate_time_var(dt, "date_col", "test_arg"))

  # Should accept POSIXt
  expect_silent(stacked:::.validate_time_var(dt, "posix_col", "test_arg"))

  # Should reject character
  expect_error(
    stacked:::.validate_time_var(dt, "char_col", "test_arg"),
    "must be numeric, Date, or POSIXt"
  )
})
