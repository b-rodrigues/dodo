test_that("destring converts strings with ignore() and force, and errors without force", {
  df <- data.frame(
    price_s = c("$1,200", "$350.5", "", "N/A"),
    stringsAsFactors = FALSE
  )

  # Without force, "N/A" must error
  res_err <- run_do_string(
    c('qui use "input.dta", clear', 'destring price_s, replace ignore("$,")'),
    input_df = df
  )
  on.exit(unlink(res_err$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_err$status != 0L)

  # With force + ignore, converts valid numbers and turns "N/A" and "" into missing
  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      'destring price_s, generate(price) ignore("$,") force',
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.numeric(actual$price), c(1200, 350.5, NA_real_, NA_real_))
})

test_that("tostring converts numeric variables to strings with replace and generate()", {
  df <- data.frame(code = c(10, 20, NA_real_, 35))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "tostring code, generate(code_s)",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.character(actual$code_s), c("10", "20", ".", "35"))
})

test_that("encode and decode round-trip string categories and value labels", {
  df <- data.frame(
    region = c("West", "East", "North", "East", ""),
    stringsAsFactors = FALSE
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "encode region, generate(reg_id)",
      "decode reg_id, generate(reg_back)",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(res$workdir, "out.dta"))
  # Alphabetical order: East=1, North=2, West=3, ""=NA
  expect_identical(as.numeric(haven::zap_labels(actual$reg_id)), c(3, 1, 2, 1, NA_real_))
  expect_identical(
    attr(actual$reg_id, "labels", exact = TRUE),
    c(East = 1, North = 2, West = 3)
  )
  expect_identical(as.character(actual$reg_back), c("West", "East", "North", "East", ""))
})

test_that("recode applies ranges, lists, missing, and else rules in order", {
  df <- data.frame(age = c(15, 22, 35, 65, NA_real_))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "recode age (min/17 = 1) (18/64 = 2) (65/max = 3) (missing = 9), generate(age_cat)",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.numeric(actual$age_cat), c(1, 2, 2, 3, 9))
})
