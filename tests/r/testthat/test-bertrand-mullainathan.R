test_that("bertrand-mullainathan-replication 01_clean -> 02_table1 -> 03_table4 runs end-to-end and matches R", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "bertrand-mullainathan-replication", "files")
  raw_dta <- file.path(proj, "data", "raw", "lakisha_aer.dta")
  skip_if_not(file.exists(raw_dta), "lakisha_aer.dta not present")

  workdir <- tempfile("dodo-bm-")
  dir.create(file.path(workdir, "data", "raw"), recursive = TRUE)
  dir.create(file.path(workdir, "do"), recursive = TRUE)
  dir.create(file.path(workdir, "out"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  file.copy(raw_dta, file.path(workdir, "data", "raw", "lakisha_aer.dta"))
  for (f in c("01_clean.do", "02_table1.do", "03_table4.do")) {
    file.copy(file.path(proj, "do", f), file.path(workdir, "do", f))
  }

  # Master wrapper setting global out to our isolated temp out/ directory
  master <- file.path(workdir, "run_all.do")
  writeLines(c(
    'clear',
    'global out "out"',
    'do "do/01_clean.do"',
    'do "do/02_table1.do"',
    'do "do/03_table4.do"'
  ), master)

  res <- run_dodo(master, workdir = workdir, ignore_cd = TRUE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  cleaned_path <- file.path(workdir, "out", "capstone_cleaned.dta")
  expect_true(file.exists(cleaned_path))
  expect_true(file.exists(file.path(workdir, "out", "balance_table.docx")))
  expect_true(file.exists(file.path(workdir, "out", "Table_1.docx")))
  expect_true(file.exists(file.path(workdir, "out", "Table_4.docx")))

  # Verify cleaned dataset and classic Bertrand & Mullainathan (2004) callback rates against R
  cleaned <- haven::read_dta(cleaned_path)
  expect_identical(nrow(cleaned), 4870L)

  white_rate <- mean(cleaned$call[cleaned$black == 0])
  black_rate <- mean(cleaned$call[cleaned$black == 1])
  # Famous result: ~9.65% for White names, ~6.45% for African-American names
  expect_equal(white_rate, 0.09650924, tolerance = 1e-6)
  expect_equal(black_rate, 0.06447639, tolerance = 1e-6)

  # Verify prtest two-sample z-test p-value matches R prop.test(correct = FALSE)
  n_w <- sum(cleaned$black == 0)
  n_b <- sum(cleaned$black == 1)
  k_w <- sum(cleaned$call[cleaned$black == 0])
  k_b <- sum(cleaned$call[cleaned$black == 1])
  pt_r <- prop.test(c(k_w, k_b), c(n_w, n_b), correct = FALSE)$p.value

  check_pr <- file.path(workdir, "check_prtest.do")
  writeLines(c(
    'use "out/capstone_cleaned.dta", clear',
    'prtest call, by(black)',
    sprintf('assert abs(r(P_1) - %.10f) < 1e-8', white_rate),
    sprintf('assert abs(r(P_2) - %.10f) < 1e-8', black_rate),
    sprintf('assert abs(r(p) - %.10f) < 1e-6', pt_r),
    'codebook call black'
  ), check_pr)
  res_pr <- run_dodo(check_pr, workdir = workdir)
  expect_identical(res_pr$status, 0L, info = res_pr$output)
})
