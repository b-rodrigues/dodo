# Plain-Stata corpus enrichment imported 2026-12-24:
#   - arts-stata-iacanay (MIT)
#   - estout-benjann (MIT)
#   - ietoolkit-worldbank (MIT)
#   - repkit-worldbank (MIT)
#   - stata-require-sergiocorreia (MIT)
#   - Stata-pkg-itemresponsewarehouse (MIT)
#   - ImageConcernsPledgestoGiveBlood-chrjmeyer (MIT)
#   - bbdaniels-stata (MIT)
# Ground truth used: replication.md table output, haven/ReadStat on bundled
# .dta files, upstream CSV/TSV fixtures, and R-computed expectations.
# Blocked upstream command suites are skipped and tracked in docs/roadmap.md.

stata_enriched_val <- function(lines, key) {
  ln <- grep(paste0("^\\s*", key, "="), lines, value = TRUE)[1]
  if (is.na(ln)) {
    return(NA_character_)
  }
  trimws(sub(paste0("^\\s*", key, "="), "", ln))
}

test_that("corpus: ImageConcernsPledgestoGiveBlood Table 4 matches replication.md ground truth", {
  root <- repo_root()
  proj <- file.path(
    root, "corpus", "projects", "ImageConcernsPledgestoGiveBlood-chrjmeyer", "files"
  )
  data_path <- file.path(proj, "data", "data_table_4.dta")
  md_path <- file.path(proj, "replication.md")
  skip_if_not(
    file.exists(data_path) && file.exists(md_path),
    "ImageConcernsPledgestoGiveBlood corpus project not present"
  )

  md <- readLines(md_path, warn = FALSE, encoding = "UTF-8")
  row_lines <- grep("^\\s*[0-9]+\\. \\|", md, value = TRUE)
  parse_counts <- function(line) {
    toks <- strsplit(trimws(line), "\\s+")[[1]]
    toks <- toks[toks != "|"]
    if (length(toks) < 7) {
      return(NULL)
    }
    nums <- suppressWarnings(as.numeric(tail(toks, 5)))
    if (any(is.na(nums))) {
      return(NULL)
    }
    nums
  }
  t4_row <- function(label, occurrence = 1L) {
    hits <- grep(label, row_lines, fixed = TRUE, value = TRUE)
    parsed <- Filter(Negate(is.null), lapply(hits, parse_counts))
    expect_true(length(parsed) >= occurrence, info = label)
    parsed[[occurrence]]
  }

  row_names <- c(
    "ALL", "MATCH", "PREVDON", "PLEDGED", "PLEDGED_DON", "DIDNOTPLEDGE", "DIDNOT_DON"
  )
  gt <- rbind(
    t4_row("All Participants"),
    t4_row("Matched with donor databases"),
    t4_row("Previously donated with either blood collector"),
    t4_row("Pledged a donation in study"),
    t4_row("of which donated", 1L),
    t4_row("Did not pledge a donation in study"),
    t4_row("of which donated", 2L)
  )
  colnames(gt) <- c("WHOLE", "CHAR_PRIV", "CHAR_PUBL", "COMM_PRIV", "COMM_PUBL")
  rownames(gt) <- row_names

  # Guard the replication.md parser against picking the wrong table columns.
  expect_equal(unname(gt["ALL", ]), c(614, 198, 157, 135, 124))
  expect_equal(unname(gt["MATCH", ]), c(596, 193, 151, 131, 121))
  expect_equal(unname(gt["PLEDGED_DON", ]), c(1, 1, 0, 0, 0))
  expect_equal(unname(gt["DIDNOT_DON", ]), c(4, 3, 0, 0, 1))

  row_conds <- c(
    "",
    "matched == 1",
    "already_donor != 0",
    "donation_willing == 1 & matched == 1",
    "donation_willing == 1 & matched == 1 & donated_during_study_period == 1",
    "donation_willing == 0 & matched == 1",
    "donation_willing == 0 & matched == 1 & donated_during_study_period == 1"
  )
  col_conds <- c(
    "",
    "donation_treatment == 0 & socialimage == 0",
    "donation_treatment == 0 & socialimage == 1",
    "donation_treatment == 1 & socialimage == 0",
    "donation_treatment == 1 & socialimage == 1"
  )

  workdir <- tempfile("dodo-imageconcerns-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(data_path, file.path(workdir, "data_table_4.dta"))

  script <- c(
    'use "data_table_4.dta", clear',
    'gen byte matched = (!missing(donated_during_study_period))'
  )
  for (i in seq_along(row_conds)) {
    for (j in seq_along(col_conds)) {
      conds <- c(row_conds[i], col_conds[j])
      conds <- conds[nzchar(conds)]
      cond <- if (length(conds) > 0) paste(" if", paste(conds, collapse = " & ")) else ""
      script <- c(
        script,
        paste0("count", cond),
        sprintf('display "T4_%s_%s=" r(N)', row_names[i], colnames(gt)[j])
      )
    }
  }
  do_file <- file.path(workdir, "table4_counts.do")
  writeLines(script, do_file)
  res <- run_dodo(do_file, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  for (i in seq_along(row_names)) {
    for (j in seq_len(ncol(gt))) {
      key <- paste0("T4_", row_names[i], "_", colnames(gt)[j])
      expect_equal(
        as.numeric(stata_enriched_val(res$lines, key)),
        unname(gt[i, j]),
        info = key
      )
    }
  }
})

test_that("corpus: arts-stata base01.dta matches haven oracle and Stata summarize statistics", {
  dta_path <- file.path(
    repo_root(), "corpus", "projects", "arts-stata-iacanay", "files",
    "v.1.1.1", "base01.dta"
  )
  skip_if_not(file.exists(dta_path), "arts-stata corpus project not present")

  df <- haven::read_dta(dta_path)
  expect_equal(nrow(df), 3821L)
  expect_equal(ncol(df), 25L)

  workdir <- tempfile("dodo-arts-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(dta_path, file.path(workdir, "base01.dta"))
  script <- file.path(workdir, "arts_summary.do")
  writeLines(c(
    'use "base01.dta", clear',
    'display "ARTS_N=" _N',
    'summarize zakaibag',
    'display "ARTS_MEAN_ZAK=" %18.12f r(mean)',
    'display "ARTS_SD_ZAK=" %18.12f r(sd)',
    'summarize treated',
    'display "ARTS_MEAN_TREATED=" %18.12f r(mean)',
    'count if treated == 1',
    'display "ARTS_TREATED_1=" r(N)',
    'count if treated == 0',
    'display "ARTS_TREATED_0=" r(N)'
  ), script)
  res <- run_dodo(script, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  val <- function(key) as.numeric(stata_enriched_val(res$lines, key))
  expect_equal(val("ARTS_N"), 3821)
  expect_equal(val("ARTS_MEAN_ZAK"), mean(as.numeric(df$zakaibag)), tolerance = 1e-9)
  expect_equal(val("ARTS_SD_ZAK"), sd(as.numeric(df$zakaibag)), tolerance = 1e-9)
  expect_equal(val("ARTS_MEAN_TREATED"), mean(as.numeric(df$treated)), tolerance = 1e-9)
  expect_equal(val("ARTS_TREATED_1"), sum(as.numeric(df$treated) == 1))
  expect_equal(val("ARTS_TREATED_0"), sum(as.numeric(df$treated) == 0))
})

test_that("corpus: bbdaniels-stata dayofweek.ado matches R weekday ground truth", {
  pkg_dir <- file.path(
    repo_root(), "corpus", "projects", "bbdaniels-stata", "files", "pkg"
  )
  skip_if_not(
    file.exists(file.path(pkg_dir, "dayofweek.ado")),
    "bbdaniels-stata corpus project not present"
  )

  dates <- as.Date("2024-01-01") + 0:13
  expected <- as.POSIXlt(dates)$wday # 0 = Sunday, 1 = Monday, ..., 6 = Saturday

  workdir <- tempfile("dodo-dayofweek-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  script <- c(
    sprintf('adopath ++ "%s"', normalizePath(pkg_dir, winslash = "/")),
    "clear",
    sprintf("set obs %d", length(dates)),
    "gen double d = td(01jan2024) + _n - 1",
    "dayofweek d, gen(dowv)"
  )
  for (i in seq_along(dates)) {
    script <- c(script, sprintf('display "DOW%d=" dowv[%d]', i, i))
  }
  do_file <- file.path(workdir, "dayofweek.do")
  writeLines(script, do_file)
  res <- run_dodo(do_file, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  for (i in seq_along(dates)) {
    key <- paste0("DOW", i)
    expect_equal(
      as.numeric(stata_enriched_val(res$lines, key)),
      expected[i],
      info = paste(format(dates[i]), "expected", weekdays(dates[i]))
    )
  }
})

test_that("corpus: estout esttab regression table matches R lm() ground truth", {
  estout_dir <- file.path(
    repo_root(), "corpus", "projects", "estout-benjann", "files"
  )
  auto_dta <- file.path(
    repo_root(), "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  skip_if_not(
    file.exists(file.path(estout_dir, "esttab.ado")) && file.exists(auto_dta),
    "estout-benjann or auto.dta not present"
  )

  df <- as.data.frame(haven::read_dta(auto_dta))
  fit <- lm(price ~ weight + mpg, data = df)
  coefs <- coef(fit)
  ses <- summary(fit)$coefficients[, "Std. Error"]

  workdir <- tempfile("dodo-esttab-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto_dta, file.path(workdir, "auto.dta"))
  script <- file.path(workdir, "esttab.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(estout_dir, winslash = "/")),
    'use "auto.dta", clear',
    "regress price weight mpg",
    "eststo m1",
    'esttab m1 using "out.csv", replace se b(3) se(3)',
    'display "ESTOUT_DONE"'
  ), script)
  res <- run_dodo(script, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  csv <- paste(readLines(file.path(workdir, "out.csv"), warn = FALSE), collapse = "\n")
  expect_true(grepl(sprintf("%.3f", coefs["weight"]), csv, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", coefs["mpg"]), csv, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", coefs["(Intercept)"]), csv, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", ses["weight"]), csv, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", ses["mpg"]), csv, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", ses["(Intercept)"]), csv, fixed = TRUE))
})

test_that("corpus: Stata-pkg offline unit.do matches JSON fixtures ground truth", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "Stata-pkg-itemresponsewarehouse", "files"
  )
  unit_path <- file.path(proj, "tests", "unit.do")
  skip_if_not(file.exists(unit_path), "Stata-pkg corpus project not present")

  workdir <- tempfile("dodo-irw-unit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(file.path(proj, "tests"), workdir, recursive = TRUE)
  script <- file.path(workdir, "run_unit.do")
  writeLines(c(
    sprintf('cd "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    'do "tests/unit.do"'
  ), script)
  res <- run_dodo(script, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("UNIT CHECKS PASSED", res$lines, fixed = TRUE)), info = res$output)
  expect_false(any(grepl("^\\s*FAIL\\s", res$lines)), info = res$output)
})

test_that("corpus: repkit repadolog fixtures match upstream ground-truth CSV", {
  fixtures <- file.path(
    repo_root(), "corpus", "projects", "repkit-worldbank", "files", "src", "tests",
    "repadolog", "test-trk-files"
  )
  skip_if_not(dir.exists(fixtures), "repkit corpus project not present")
  skip(paste(
    "blocked on adofile parsing/frame support needed by repadolog.ado;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: ietoolkit upstream tests match iebaltab ground truth", {
  ado_path <- file.path(
    repo_root(), "corpus", "projects", "ietoolkit-worldbank", "files", "src", "ado",
    "iebaltab.ado"
  )
  skip_if_not(file.exists(ado_path), "ietoolkit corpus project not present")
  skip(paste(
    "blocked on upstream test setup (net install/repkit) and return-matrix",
    "syntax required by iebaltab.ado; see docs/roadmap.md"
  ))
})

test_that("corpus: stata-require test suite matches benchmark/ground-truth.tsv", {
  tsv_path <- file.path(
    repo_root(), "corpus", "projects", "stata-require-sergiocorreia", "files",
    "benchmark", "ground-truth.tsv"
  )
  skip_if_not(file.exists(tsv_path), "stata-require corpus project not present")
  skip(paste(
    "blocked on c() characteristic support and require.ado execution;",
    "see docs/roadmap.md"
  ))
})
