test_that("local and global macros expand in commands and expressions", {
  df <- data.frame(x = c(1, 2, 3))

  res <- run_do_string(
    c(
      'global out_name "macro_out"',
      "local mult = 2 + 3",
      'local col "scaled"',
      'use "input.dta", clear',
      "gen double `col' = x * `mult'",
      'save "${out_name}.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(x = c(1, 2, 3), scaled = c(5, 10, 15))
  expect_dta_matches_df(file.path(res$workdir, "macro_out.dta"), expected)
})

test_that("if / else if / else blocks branch on c(username) and scalar conditions", {
  script <- c(
    'if c(username) == "alice" {',
    '  display "branch_alice"',
    '}',
    'else if c(username) == "bob" {',
    '  display "branch_bob"',
    '}',
    'else {',
    '  display "branch_other"',
    '}'
  )

  for (pair in list(c("alice", "branch_alice"), c("bob", "branch_bob"), c("carol", "branch_other"))) {
    res <- run_do_string(script, username = pair[1], quiet = FALSE)
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L, info = res$output)
    expect_identical(res$lines, pair[2])
  }
})

test_that("capture swallows command errors while uncaptured errors fail", {
  df <- data.frame(x = c(1, 2))

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "capture drop nonexistent",
      "gen double y = x + 1",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(x = c(1, 2), y = c(2, 3))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("exit stops execution with zero or non-zero status", {
  res_ok <- run_do_string(
    c(
      'display "before_exit"',
      "exit",
      'display "after_exit"'
    ),
    quiet = FALSE
  )
  on.exit(unlink(res_ok$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_ok$status, 0L, info = res_ok$output)
  expect_identical(res_ok$lines, "before_exit")

  res_err <- run_do_string("exit 601")
  on.exit(unlink(res_err$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_err$status != 0L)
  expect_match(res_err$output, "601")
})

test_that("do and run execute nested scripts and preserve dataset mutations", {
  df <- data.frame(x = c(1, 2, 3))
  workdir <- tempfile("dodo-nested-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  haven::write_dta(df, file.path(workdir, "input.dta"))
  writeLines(
    c(
      "gen double y = x * 2",
      "exit"
    ),
    file.path(workdir, "child_do.do")
  )
  writeLines(
    c(
      "gen double z = y + 1"
    ),
    file.path(workdir, "child_run.do")
  )
  master <- file.path(workdir, "master.do")
  writeLines(
    c(
      'use "input.dta", clear',
      'do "child_do.do"',
      'run "child_run.do"',
      'save "out.dta", replace'
    ),
    master
  )

  res <- run_dodo(master, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(x = c(1, 2, 3), y = c(2, 4, 6), z = c(3, 5, 7))
  expect_dta_matches_df(file.path(workdir, "out.dta"), expected)
})

test_that("comments (*, //, /* */) and /// continuations are handled cleanly", {
  df <- data.frame(x = c(1, 2))

  res <- run_do_string(
    c(
      "* full-line comment",
      'use "input.dta", clear // inline comment',
      "/* block",
      "   comment */",
      "gen double y = x + ///",
      "    10",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(x = c(1, 2), y = c(11, 12))
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("cd respects --ignore-cd flag", {
  res_ignored <- run_do_string(
    c(
      'cd "/nonexistent/path/for/dodo/test"',
      'display "continued"'
    ),
    ignore_cd = TRUE,
    quiet = FALSE
  )
  on.exit(unlink(res_ignored$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_ignored$status, 0L, info = res_ignored$output)
  expect_identical(res_ignored$lines, "continued")

  res_enforced <- run_do_string(
    'cd "/nonexistent/path/for/dodo/test"',
    ignore_cd = FALSE
  )
  on.exit(unlink(res_enforced$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_enforced$status != 0L)
  expect_match(res_enforced$output, "directory not found", ignore.case = TRUE)
})
