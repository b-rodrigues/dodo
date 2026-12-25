# Wave 17: end-to-end verification of 7 open-licensed data-management,
# table-reporting, occupational-classification, and date-time workflow packages
# from the local corpus — matthieugomez-sumup, tamerge-povertyaction,
# bbdaniels-hashdata, oesch-sikaiser, meiting-wang-wmtreg,
# fahad-mirza-stata-date-time-tutorial, and
# fahad-mirza-tag-observations-same-value-stata — verified against exact
# independent R oracles and bundled Stata ground-truth outputs.

w17_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

test_that("wave17: matthieugomez-sumup grouped summary stats match exact R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "matthieugomez-sumup", "files")
  skip_if_not(dir.exists(pkg), "matthieugomez-sumup not present")

  workdir <- tempfile("dodo-w17-sumup-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(501)
  g <- rep(1:4, each = 25L)
  x <- rnorm(100, mean = g * 2, sd = 0.5 * g)
  dta <- file.path(workdir, "in.dta")
  haven::write_dta(data.frame(g = g, x = x), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "sumup x, by(g) statistics(mean sd median)"
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Verify printed group means, SDs, medians, and overall total against R
  nums <- suppressWarnings(as.numeric(trimws(res$lines)))
  nums <- nums[!is.na(nums)]
  for (k in 1:4) {
    xk <- x[g == k]
    expect_true(any(abs(nums - mean(xk)) < 1e-4), info = sprintf("missing group %d mean", k))
    expect_true(any(abs(nums - sd(xk)) < 1e-4), info = sprintf("missing group %d sd", k))
    expect_true(any(abs(nums - median(xk)) < 1e-4), info = sprintf("missing group %d median", k))
  }
  expect_true(any(abs(nums - mean(x)) < 1e-4))
  expect_true(any(abs(nums - sd(x)) < 1e-4))
  expect_true(any(abs(nums - median(x)) < 1e-4))
})

test_that("wave17: tamerge-povertyaction reproduces bundled Stata merged.dta ground truth", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "tamerge-povertyaction", "files")
  ex_dir <- file.path(pkg, "example")
  in_dta <- file.path(ex_dir, "Sample Form - Auditing.dta")
  ref_dta <- file.path(ex_dir, "merged.dta")
  skip_if_not(file.exists(in_dta) && file.exists(ref_dta), "tamerge example not present")

  workdir <- tempfile("dodo-w17-tamerge-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(ex_dir, workdir, recursive = TRUE)
  staged_ex <- file.path(workdir, "example")
  out_dta <- file.path(workdir, "ta_merged.dta")

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', file.path(staged_ex, "Sample Form - Auditing.dta")),
    sprintf('tamerge text_audit, media("%s") save("%s")',
            staged_ex, out_dta)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_true(file.exists(out_dta))

  got <- haven::read_dta(out_dta)
  ref <- haven::read_dta(ref_dta)
  expect_equal(nrow(got), nrow(ref))
  # Compare all core ID and SurveyCTO text-audit duration columns against bundled Stata merged.dta
  shared <- c("KEY", "surveyor", "ta_intronote", "ta_consent", "ta_name", "ta_age", "ta_confirmnote")
  expect_true(all(shared %in% names(got)))
  ord_g <- order(got$KEY)
  ord_r <- order(ref$KEY)
  for (col in shared) {
    vg <- got[[col]][ord_g]
    vr <- ref[[col]][ord_r]
    if (is.numeric(vr)) {
      expect_equal(as.numeric(vg), as.numeric(vr), tolerance = 1e-6, info = col)
    } else {
      expect_equal(as.character(vg), as.character(vr), info = col)
    }
  }
})

test_that("wave17: bbdaniels-hashdata creates, verifies, and rejects modified dataset signatures", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbdaniels-hashdata", "files")
  skip_if_not(dir.exists(pkg), "bbdaniels-hashdata not present")

  workdir <- tempfile("dodo-w17-hashdata-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  out_dta <- file.path(workdir, "hashed.dta")

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    "clear",
    "set obs 15",
    "gen id = _n",
    "gen val = _n * 3.5",
    sprintf('hashdata using "%s", replace reset', out_dta),
    sprintf('hashdata using "%s", replace', out_dta),
    'di "OK_SAME=1"',
    "replace val = 9999 in 7",
    sprintf('capture hashdata using "%s", replace', out_dta),
    'di "RC_DIFF=" _rc'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_true(file.exists(out_dta))
  expect_equal(w17_grab(res$lines, "OK_SAME"), 1)
  expect_equal(w17_grab(res$lines, "RC_DIFF"), 9)
})

test_that("wave17: oesch-sikaiser maps ISCO-08 codes to exact Oesch 16/8/5-class schema", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "oesch-sikaiser", "files")
  skip_if_not(dir.exists(pkg), "oesch-sikaiser not present")

  workdir <- tempfile("dodo-w17-oesch-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  out_dta <- file.path(workdir, "oesch_out.dta")

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    "clear",
    "set obs 16",
    "gen isco = .",
    "gen emplrel = 1",
    "gen emplno = 0",
    "replace isco = 1110 in 1",
    "replace emplrel = 2 in 1",
    "replace emplno = 12 in 1",
    "replace isco = 2142 in 2",
    "replace emplrel = 2 in 2",
    "replace isco = 1110 in 3",
    "replace emplrel = 2 in 3",
    "replace emplno = 3 in 3",
    "replace isco = 1110 in 4",
    "replace emplrel = 2 in 4",
    "replace isco = 2142 in 5",
    "replace isco = 3112 in 6",
    "replace isco = 7212 in 7",
    "replace isco = 8111 in 8",
    "replace isco = 1110 in 9",
    "replace isco = 1411 in 10",
    "replace isco = 4110 in 11",
    "replace isco = 4132 in 12",
    "replace isco = 2310 in 13",
    "replace isco = 3221 in 14",
    "replace isco = 5120 in 15",
    "replace isco = 9112 in 16",
    "iscooesch c16, isco(isco) emplrel(emplrel) emplno(emplno) sixteen",
    "oesch c8, oesch(oesch16_c16) eight",
    "oesch c5, oesch(oesch16_c16) five",
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  got <- haven::read_dta(out_dta)
  c16 <- as.numeric(got$oesch16_c16)
  c8 <- as.numeric(got$oesch8_c8)
  c5 <- as.numeric(got$oesch5_c5)
  # All 16 Oesch classes 1..16 mapped exactly from ISCO-08 + employment status
  expect_equal(c16, 1:16)
  # Exact Oesch 16 -> 8 collapse table: (1,2)->1, (3,4)->2, ..., (15,16)->8
  expect_equal(c8, ceiling((1:16) / 2))
  # Exact Oesch 16 -> 5 collapse table:
  # {1,2,5,9,13}->1 (Higher-grade service), {6,10,14}->2 (Lower-grade service),
  # {3,4}->3 (Small business owners), {7,11,15}->4 (Skilled workers), {8,12,16}->5 (Unskilled workers)
  map5 <- c(1, 1, 3, 3, 1, 2, 4, 5, 1, 2, 4, 5, 1, 2, 4, 5)
  expect_equal(c5, map5)
})

test_that("wave17: meiting-wang-wmtreg formats OLS regression table matching exact R lm() oracle", {
  root <- repo_root()
  estout_pkg <- file.path(root, "corpus", "projects", "estout-benjann", "files")
  pkg <- file.path(root, "corpus", "projects", "meiting-wang-wmtreg", "files")
  skip_if_not(dir.exists(estout_pkg) && dir.exists(pkg), "wmtreg/estout not present")

  workdir <- tempfile("dodo-w17-wmtreg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(601)
  n <- 80L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1.2 + 2.1 * x1 - 0.8 * x2 + rnorm(n, sd = 0.7)
  dta <- file.path(workdir, "reg.dta")
  haven::write_dta(data.frame(y = y, x1 = x1, x2 = x2), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', estout_pkg),
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "regress y x1 x2",
    "est sto m1",
    "wmtreg m1"
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  fit <- summary(lm(y ~ x1 + x2))
  out_txt <- paste(res$lines, collapse = "\n")
  expect_true(grepl(sprintf("%.3f", coef(fit)["x1", "Estimate"]), out_txt, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", coef(fit)["x2", "Estimate"]), out_txt, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", coef(fit)["(Intercept)", "Estimate"]), out_txt, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", fit$r.squared), out_txt, fixed = TRUE))
})

test_that("wave17: fahad-mirza-stata-date-time-tutorial reproduces exact R Date/POSIXct calculations", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "fahad-mirza-stata-date-time-tutorial", "files")
  do_file <- file.path(pkg, "date_time_tutorial.do")
  dta_file <- file.path(pkg, "date_time_tutorial.dta")
  skip_if_not(file.exists(do_file) && file.exists(dta_file), "date-time-tutorial not present")

  workdir <- tempfile("dodo-w17-dt-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(dta_file, file.path(workdir, "date_time_tutorial.dta"))
  out_dta <- file.path(workdir, "dt_out.dta")

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    readLines(do_file, warn = FALSE),
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  got <- haven::read_dta(out_dta)
  # haven::read_dta decodes %td columns to R Date and %tc columns to R POSIXct
  expected_dates <- c("1960-01-01", "1955-07-04", "1963-11-22", "1959-02-14")
  expect_equal(as.character(as.Date(got$bday)), expected_dates)
  expect_equal(as.character(as.Date(got$bday3)), expected_dates)
  expect_equal(as.numeric(got$bdaymth3), c(1, 7, 11, 2))
  expect_equal(as.numeric(got$bdayday3), c(1, 4, 22, 14))
  expect_equal(as.numeric(got$bdayyr3), c(1960, 1955, 1963, 1959))
  expect_true(all(!is.na(got$comp_time) & !is.na(got$subm_time)))
  expect_equal(as.numeric(got$elapsed),
               as.numeric(difftime(got$subm_time, got$comp_time, units = "mins")),
               tolerance = 1e-6)
  expect_true(all(got$subm_month >= 1 & got$subm_month <= 12))
})

test_that("wave17: fahad-mirza-tag-observations-same-value-stata matches exact R row-equality oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "fahad-mirza-tag-observations-same-value-stata", "files")
  do_file <- file.path(pkg, "Duplicates_by_Row_Stata_v2.do")
  skip_if_not(file.exists(do_file), "tag-observations not present")

  workdir <- tempfile("dodo-w17-rowdup-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  out_dta <- file.path(workdir, "rowdup_out.dta")

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    readLines(do_file, warn = FALSE),
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  got <- haven::read_dta(out_dta)
  expect_true(nrow(got) > 0L)
  # Check that the script tagged rows where var1 == var3 == var5 with 1 (and missing otherwise)
  expected_same <- as.numeric(got$var1 == got$var3 & got$var3 == got$var5)
  expect_true("tag" %in% names(got))
  expect_equal(as.numeric(!is.na(got$tag) & got$tag == 1), expected_same)
})
