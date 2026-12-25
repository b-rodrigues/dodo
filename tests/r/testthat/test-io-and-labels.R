test_that("use, save, clear, and replace/clear option guards work", {
  df <- data.frame(id = c(1, 2, 3), val = c(10, 20, 30))

  # Save without extension auto-appends .dta
  res <- run_do_string(
    c(
      'use "input.dta", clear',
      'save "out_no_ext"'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  out_path <- file.path(res$workdir, "out_no_ext.dta")
  expect_true(file.exists(out_path))
  expect_dta_matches_df(out_path, df)

  # Overwriting without , replace fails
  res_no_replace <- run_do_string(
    c(
      'use "input.dta", clear',
      'save "input.dta"'
    ),
    input_df = df
  )
  on.exit(unlink(res_no_replace$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_no_replace$status != 0L)
  expect_match(res_no_replace$output, "already exists", ignore.case = TRUE)

  # Overwriting with , replace succeeds
  res_replace <- run_do_string(
    c(
      'use "input.dta", clear',
      'save "input.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res_replace$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_replace$status, 0L, info = res_replace$output)

  # Second use without , clear fails when modified data is in memory (c(changed)==1)
  res_no_clear <- run_do_string(
    c(
      'use "input.dta"',
      "gen __dirty = 1",
      'use "input.dta"'
    ),
    input_df = df
  )
  on.exit(unlink(res_no_clear$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_no_clear$status != 0L)
  expect_match(res_no_clear$output, "clear", ignore.case = TRUE)

  # clear removes dataset from memory so save fails
  res_clear <- run_do_string(
    c(
      'use "input.dta", clear',
      "clear",
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res_clear$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_clear$status != 0L)
  expect_match(res_clear$output, "no data in memory", ignore.case = TRUE)
})

test_that("label variable updates labels and preserves existing dataset metadata", {
  df <- data.frame(
    id = c(1L, 2L, 3L),
    group = haven::labelled(
      c(1L, 2L, 1L),
      labels = c(Control = 1L, Treatment = 2L)
    ),
    score = c(5.5, 6.5, 7.5)
  )
  attr(df, "label") <- "Experiment dataset"
  attr(df$id, "label") <- "Participant ID"
  attr(df$score, "label") <- "Original score label"
  attr(df$score, "format.stata") <- "%9.2f"

  res <- run_do_string(
    c(
      'use "input.dta", clear',
      'label variable score "Updated score label"',
      'save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expected <- df
  attr(expected$score, "label") <- "Updated score label"
  expect_dta_matches_df(
    file.path(res$workdir, "out.dta"),
    expected,
    check_labels = TRUE,
    check_formats = TRUE
  )
})
