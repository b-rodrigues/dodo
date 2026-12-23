test_that("count prints total and conditional observation counts", {
  df <- data.frame(x = c(1, 5, 10, NA_real_, 20))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "count",
      "count if x >= 5 & !missing(x)"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  counts <- trimws(res$lines)
  expect_identical(counts, c("5", "3"))
})

test_that("summarize / sum prints Obs, Mean, Std. dev., Min, Max and handles missing values", {
  df <- data.frame(
    x = c(10, 20, 30, NA_real_),
    all_miss = c(NA_real_, NA_real_, NA_real_, NA_real_)
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "summarize x all_miss"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_match(res$output, "Variable\\s*\\|\\s*Obs\\s+Mean\\s+Std\\. dev\\.\\s+Min\\s+Max")
  expect_match(res$output, "x\\s*\\|\\s*3\\s+20\\.0000\\s+10\\.0000\\s+10\\.0000\\s+30\\.0000")
  expect_match(res$output, "all_miss\\s*\\|\\s*0\\s+\\.")
})

test_that("tabulate / tab prints frequency counts including missing values", {
  df <- data.frame(cat = c("b", "a", "b", "a", "b"), stringsAsFactors = FALSE)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "tab cat"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_match(res$output, "cat\\s*\\|\\s*Freq\\.")
  expect_match(res$output, "a\\s*\\|\\s*2")
  expect_match(res$output, "b\\s*\\|\\s*3")
})

test_that("tabulate, summarize(var) computes per-group Mean, Std. dev., Freq., Total, and r()", {
  df <- data.frame(
    grp = c(1, 1, 1, 2, 2, NA_real_),
    val = c(10, 20, 30, 5, NA_real_, 99)
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "tabulate grp, summarize(val)",
      "assert r(N) == 4",
      "assert r(r) == 2"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_match(res$output, "Summary of val")
  expect_match(res$output, "Mean\\s+Std\\. dev\\.\\s+Freq\\.")
  expect_match(res$output, "1\\s*\\|\\s*20\\.0000\\s+10\\.0000\\s+3")
  expect_match(res$output, "2\\s*\\|\\s*5\\.0000\\s+\\.\\s+1")
  expect_match(res$output, "Total\\s*\\|\\s*16\\.2500")

  # Unknown summarize variable must error
  res_err <- run_do_string(
    c('qui use "input.dta", clear', "tabulate grp, summarize(no_such_var)"),
    input_df = df
  )
  on.exit(unlink(res_err$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_err$status != 0L)
})

test_that("display / di respects quietly and noisily prefixes", {
  res <- run_do_string(
    c(
      'display "visible_1"',
      'qui display "hidden_1"',
      'quietly display "hidden_2"',
      'noi di "visible_2"'
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_identical(res$lines, c("visible_1", "visible_2"))
})


test_that("summarize respects if qualifier after in-range replace (rolled in from critical_bugs.rs)", {
  root <- repo_root()
  data_path <- file.path(root, "corpus", "projects", "intro-to-stata", "files", "classroom", "wage_survey.dta")
  skip_if_not(file.exists(data_path), "wage_survey.dta not present")

  res <- run_do_string(c(
    sprintf('use "%s", clear', data_path),
    'gen z = 0',
    'replace z = 1 in 1/3',
    'summarize hwage if z == 1',
    'assert r(N) == 3'
  ), quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_match(res$output, "hwage \\|\\s+3")
})
