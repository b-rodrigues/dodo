test_that("capture sets _rc, confirm checks files/variables, and erase removes files", {
  df <- data.frame(id = c(1, 2), name = c("a", "b"), stringsAsFactors = FALSE)

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      'capture confirm file "input.dta"',
      "assert _rc == 0",
      'capture confirm file "does_not_exist.dta"',
      "assert _rc != 0",
      "capture confirm variable id name",
      "assert _rc == 0",
      "capture confirm variable no_such_var",
      "assert _rc != 0",
      'qui save "temp_to_erase.dta", replace',
      'capture confirm file "temp_to_erase.dta"',
      "assert _rc == 0",
      'erase "temp_to_erase.dta"',
      'capture confirm file "temp_to_erase.dta"',
      "assert _rc != 0"
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_false(file.exists(file.path(res$workdir, "temp_to_erase.dta")))
})

test_that("append using stacks rows, aligns disjoint columns, and supports generate()", {
  df1 <- data.frame(id = c(1, 2), x = c(10, 20), only_m = c(1, 1))
  df2 <- data.frame(id = c(3, 4), x = c(30, 40), only_u = c(2, 2))

  workdir <- tempfile("dodo-append-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  haven::write_dta(df1, file.path(workdir, "m.dta"))
  haven::write_dta(df2, file.path(workdir, "u.dta"))

  script <- file.path(workdir, "test.do")
  writeLines(
    c(
      'use "m.dta", clear',
      'append using "u.dta", generate(src)',
      'save "out.dta", replace'
    ),
    script
  )

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(
    id = c(1, 2, 3, 4),
    x = c(10, 20, 30, 40),
    only_m = c(1, 1, NA_real_, NA_real_),
    only_u = c(NA_real_, NA_real_, 2, 2),
    src = c(0, 0, 1, 1)
  )
  expect_dta_matches_df(file.path(workdir, "out.dta"), expected)
})

test_that("collapse computes group statistics accurately per [D] collapse", {
  df <- data.frame(
    grp = c(2, 1, 1, 1, 2, 3),
    x = c(10, 2, 4, 6, NA_real_, NA_real_),
    id = c(1, 2, 3, 4, 5, 6)
  )

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      "collapse (mean) mean_x = x (median) med_x = x (sum) sum_x = x (count) n_x = x (min) min_x = x (max) max_x = x (sd) sd_x = x, by(grp)",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- data.frame(
    grp = c(1, 2, 3),
    mean_x = c(4, 10, NA_real_),
    med_x = c(4, 10, NA_real_),
    sum_x = c(12, 10, 0),
    n_x = c(3, 1, 0),
    min_x = c(2, 10, NA_real_),
    max_x = c(6, 10, NA_real_),
    sd_x = c(2, NA_real_, NA_real_)
  )
  attr(expected$mean_x, "label") <- "(mean) x"
  attr(expected$med_x, "label") <- "(median) x"
  attr(expected$sum_x, "label") <- "(sum) x"
  attr(expected$n_x, "label") <- "(count) x"
  attr(expected$min_x, "label") <- "(min) x"
  attr(expected$max_x, "label") <- "(max) x"
  attr(expected$sd_x, "label") <- "(sd) x"
  expect_dta_matches_df(file.path(res$workdir, "out.dta"), expected)
})

test_that("merge m:1 and 1:1 join columns, populate _merge, and enforce key uniqueness", {
  master <- data.frame(
    id = c(1, 2, 3, 4),
    grp = c(10, 10, 20, 99),
    mval = c(100, 200, 300, 400)
  )
  using_df <- data.frame(
    grp = c(10, 20, 30),
    gmean = c(150, 300, 500)
  )

  workdir <- tempfile("dodo-merge-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  haven::write_dta(master, file.path(workdir, "master.dta"))
  haven::write_dta(using_df, file.path(workdir, "using.dta"))

  script <- file.path(workdir, "test_m1.do")
  writeLines(
    c(
      'use "master.dta", clear',
      'merge m:1 grp using "using.dta"',
      'save "out.dta", replace'
    ),
    script
  )

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  actual <- haven::read_dta(file.path(workdir, "out.dta"))
  expect_identical(nrow(actual), 5L)
  expect_identical(
    as.numeric(haven::zap_labels(actual$`_merge`)),
    c(3, 3, 3, 1, 2)
  )
  expect_identical(
    as.numeric(actual$gmean),
    c(150, 150, 300, NA_real_, 500)
  )
  expect_identical(
    attr(actual$`_merge`, "labels", exact = TRUE),
    c(
      "Master only (1)" = 1,
      "Using only (2)" = 2,
      "Matched (3)" = 3,
      "Matched (update) (4)" = 4,
      "Matched (conflict) (5)" = 5
    )
  )

  # 1:1 merge must reject duplicate keys in master (grp == 10 appears twice)
  script_dup <- file.path(workdir, "test_11_dup.do")
  writeLines(
    c(
      'use "master.dta", clear',
      'merge 1:1 grp using "using.dta"'
    ),
    script_dup
  )
  res_dup <- run_dodo(script_dup, workdir = workdir)
  expect_true(res_dup$status != 0L)
  expect_match(res_dup$output, "uniquely identify", ignore.case = TRUE)
})
