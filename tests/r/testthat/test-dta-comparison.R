test_that("expect_dta_equal accepts identical DTA files with labels and tagged NAs", {
  df <- data.frame(
    id = c(1L, 2L, 3L, 4L),
    score = c(10.5, NA_real_, haven::tagged_na("a"), haven::tagged_na("b")),
    group = haven::labelled(
      c(1L, 2L, 1L, 2L),
      labels = c(Control = 1L, Treatment = 2L)
    ),
    name = c("alice", "bob", "", "dana"),
    stringsAsFactors = FALSE
  )
  attr(df, "label") <- "Synthetic oracle test"
  attr(df$score, "label") <- "Exam score"
  attr(df$score, "format.stata") <- "%9.2f"

  f1 <- tempfile(fileext = ".dta")
  f2 <- tempfile(fileext = ".dta")
  on.exit(unlink(c(f1, f2)), add = TRUE)

  haven::write_dta(df, f1)
  haven::write_dta(df, f2)

  expect_dta_equal(f1, f2)
})

test_that("expect_dta_equal catches extended missing value tag differences", {
  df1 <- data.frame(x = c(1.0, haven::tagged_na("a")))
  df2 <- data.frame(x = c(1.0, haven::tagged_na("b")))

  f1 <- tempfile(fileext = ".dta")
  f2 <- tempfile(fileext = ".dta")
  on.exit(unlink(c(f1, f2)), add = TRUE)

  haven::write_dta(df1, f1)
  haven::write_dta(df2, f2)

  expect_failure(expect_dta_equal(f1, f2))
})

test_that("expect_dta_equal catches label and format differences", {
  df1 <- data.frame(x = c(1.0, 2.0))
  df2 <- data.frame(x = c(1.0, 2.0))
  attr(df1$x, "label") <- "Income"
  attr(df2$x, "label") <- "Earnings"

  f1 <- tempfile(fileext = ".dta")
  f2 <- tempfile(fileext = ".dta")
  on.exit(unlink(c(f1, f2)), add = TRUE)

  haven::write_dta(df1, f1)
  haven::write_dta(df2, f2)

  expect_failure(expect_dta_equal(f1, f2))
  expect_dta_equal(f1, f2, check_labels = FALSE)
})

test_that("dodo 02_cleaning_missings.do produces a valid DTA readable by haven", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script <- file.path(project_dir, "code", "02_cleaning_missings.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script), "intro-to-stata corpus script not present")
  skip_if_not(file.exists(raw_dta), "intro-to-stata raw dataset not present")

  # Copy input data into an isolated temporary working directory.
  workdir <- tempfile("dodo-intro-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res <- run_dodo(
    script = script,
    workdir = workdir,
    ignore_cd = TRUE,
    username = "adefebriady",
    quiet = TRUE
  )
  expect_identical(res$status, 0L, info = res$output)

  out_dta <- file.path(workdir, "data", "simulated", "wage_survey_clean.dta")
  expect_true(file.exists(out_dta))

  # ReadStat (via haven) must parse Dodo's output cleanly.
  raw <- haven::read_dta(raw_dta)
  cleaned <- haven::read_dta(out_dta)

  expect_gt(nrow(cleaned), 0L)
  expect_lte(nrow(cleaned), nrow(raw))
  expect_true(all(c("id", "hwage", "schooling", "age") %in% names(cleaned)))
})
