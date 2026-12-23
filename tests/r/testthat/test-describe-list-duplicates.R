test_that("describe prints variable metadata and stores r(N), r(k), r(datalabel)", {
  df <- data.frame(id = c(1, 2, 3), wage = c(10.5, 20.5, 30.5))
  attr(df, "label") <- "Wage panel"
  attr(df$wage, "label") <- "Hourly wage"

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "describe",
      "assert r(N) == 3",
      "assert r(k) == 2"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_match(res$output, "Observations:\\s+3")
  expect_match(res$output, "Variables:\\s+2")
  expect_match(res$output, "Hourly wage")
})

test_that("list prints selected observations and respects if/in and noobs", {
  df <- data.frame(id = c(1, 2, 3), name = c("alice", "bob", "carol"), stringsAsFactors = FALSE)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "list id name in 2/3, clean noobs"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_match(res$output, "bob")
  expect_match(res$output, "carol")
  expect_false(grepl("alice", res$output, fixed = TRUE))
})

test_that("duplicates report, tag, and drop follow [D] duplicates semantics", {
  df <- data.frame(
    id = c(1, 1, 2, 3, 3, 3),
    val = c(10, 20, 30, 40, 50, 60)
  )

  # report + tag
  res_tag <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui duplicates report id",
      "assert r(N) == 6",
      "assert r(unique_value) == 3",
      "duplicates tag id, generate(dup)",
      "assert r(N) == 6",
      'qui save "tagged.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res_tag$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_tag$status, 0L, info = res_tag$output)

  tagged <- haven::read_dta(file.path(res_tag$workdir, "tagged.dta"))
  expect_identical(as.numeric(tagged$dup), c(1, 1, 0, 2, 2, 2))

  # duplicates drop with varlist requires , force
  res_noforce <- run_do_string(
    c('qui use "input.dta", clear', "duplicates drop id"),
    input_df = df
  )
  on.exit(unlink(res_noforce$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_noforce$status != 0L)
  expect_match(res_noforce$output, "force", ignore.case = TRUE)

  # duplicates drop id, force keeps first occurrence of each id and sets r(N_drop) == 3
  res_drop <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "duplicates drop id, force",
      "assert r(N) == 6",
      "assert r(N_drop) == 3",
      'qui save "dedup.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res_drop$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_drop$status, 0L, info = res_drop$output)

  expected_dedup <- data.frame(id = c(1, 2, 3), val = c(10, 30, 40))
  expect_dta_matches_df(file.path(res_drop$workdir, "dedup.dta"), expected_dedup)
})
