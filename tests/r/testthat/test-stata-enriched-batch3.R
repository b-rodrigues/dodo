# Batch 3 corpus enrichment imported 2026-12-24:
#   - iefieldkit-worldbank (MIT)
#   - stata-gtools-mcaceresb (MIT)
#   - binsreg-nppackages (GPL-3.0)
#   - walking-green-line-frarent (MIT)
#   - stata-binscatter2-mdroste (MIT)
#   - DiD_Intro-benyimr (MIT)
#   - qcheck-worldbank (GPL-3.0)
# Ground truth: author-published output .dta fixtures, R/haven ReadStat on
# bundled .dta/CSV data, author-published Stata .tex tables, and R oracles.
# Blocked runtime suites are skipped and tracked in docs/roadmap.md.

stata_b3_val <- function(lines, key) {
  ln <- grep(paste0("^\\s*", key, "="), lines, value = TRUE)[1]
  if (is.na(ln)) {
    return(NA_character_)
  }
  trimws(sub(paste0("^\\s*", key, "="), "", ln))
}

expect_dta_roundtrip <- function(src_path, workdir) {
  in_path <- file.path(workdir, "input.dta")
  out_path <- file.path(workdir, "output.dta")
  tf <- file.path(workdir, "roundtrip.do")
  unlink(c(in_path, out_path))
  file.copy(src_path, in_path, overwrite = TRUE)
  writeLines(c(
    'use "input.dta", clear',
    'save "output.dta", replace'
  ), tf)
  res <- run_dodo(tf, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(src_path, res$output))
  expect_true(file.exists(out_path), info = src_path)
  expect_dta_equal(out_path, src_path, tolerance = 0, check_labels = TRUE, check_formats = TRUE)
}

test_that("corpus: iefieldkit iecompdup flags duplicate differences and output .dta fixtures round-trip", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "iefieldkit-worldbank", "files"
  )
  ado_dir <- file.path(proj, "src", "ado_files")
  auto_dta <- file.path(proj, "run", "auto_data.dta")
  skip_if_not(
    dir.exists(ado_dir) && file.exists(auto_dta),
    "iefieldkit corpus project not present"
  )

  # Independent haven oracle for the upstream iecompdup.do setup:
  # encode make (sorted levels), collapse first 5 makes into IDs 1/2/3.
  df <- haven::read_dta(auto_dta)
  expect_equal(nrow(df), 74L)
  expect_equal(ncol(df), 12L)
  uuid <- match(as.character(df$make), sort(unique(as.character(df$make))))
  uuid[uuid <= 2] <- 1
  uuid[uuid > 1 & uuid <= 5] <- 2
  uuid[uuid > 2 & uuid <= 9] <- 3
  idx <- which(uuid == 1)
  expect_length(idx, 2L)
  same <- vapply(names(df), function(v) {
    x <- df[[v]][idx]
    if (is.character(x)) {
      length(unique(x)) == 1
    } else {
      length(unique(as.numeric(x))) == 1
    }
  }, logical(1))
  expect_equal(sum(same), 4L)
  expect_equal(sum(!same), 8L)

  workdir <- tempfile("dodo-iefieldkit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto_dta, file.path(workdir, "auto_data.dta"))
  script <- file.path(workdir, "iecompdup.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(ado_dir, winslash = "/")),
    'use "auto_data.dta", clear',
    "encode make, gen(uuid)",
    "replace uuid = 1 if (uuid <= 2)",
    "replace uuid = 2 if (uuid > 1 & uuid <= 5)",
    "replace uuid = 3 if (uuid > 2 & uuid <= 9)",
    "iecompdup uuid, id(1)",
    'display "IECOMPDUP_DONE"'
  ), script)
  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("IECOMPDUP_DONE", res$lines)))
  expect_true(grepl(
    "The duplicate observations with ID = 1 have non-missing values in 12 variables",
    res$output, fixed = TRUE
  ))
  expect_true(grepl("4 variable(s) are identical across the duplicates", res$output, fixed = TRUE))
  expect_true(grepl("8 variable(s) have different values across the duplicates", res$output, fixed = TRUE))

  # Round-trip all 9 bundled .dta fixtures through Dodo and compare via haven.
  dta_files <- list.files(file.path(proj, "run"), pattern = "\\.dta$", recursive = TRUE, full.names = TRUE)
  expect_equal(length(dta_files), 9L)
  rt_dir <- file.path(workdir, "roundtrip")
  dir.create(rt_dir)
  for (path in dta_files) {
    expect_dta_roundtrip(path, rt_dir)
  }
})

test_that("corpus: stata-gtools issue fixtures round-trip through Dodo", {
  issue_dir <- file.path(
    repo_root(), "corpus", "projects", "stata-gtools-mcaceresb", "files",
    "src", "github-issues"
  )
  skip_if_not(dir.exists(issue_dir), "stata-gtools corpus project not present")
  files <- list.files(issue_dir, pattern = "\\.dta$", recursive = TRUE, full.names = TRUE)
  expect_equal(length(files), 4L)
  workdir <- tempfile("dodo-gtools-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip(path, workdir)
  }
})

test_that("corpus: stata-gtools upstream test suite (blocked on Mata parser/C plugins)", {
  test_file <- file.path(
    repo_root(), "corpus", "projects", "stata-gtools-mcaceresb", "files",
    "src", "test", "gtools_tests.do"
  )
  skip_if_not(file.exists(test_file), "stata-gtools corpus project not present")
  skip(paste(
    "blocked on _gtools_internal.mata parsing (bare colvector declarations),",
    "Mata fbufget/fopen features, and C plugin loading; reference logs are in build/;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: binsreg simulation dataset round-trips through Dodo", {
  dta_path <- file.path(
    repo_root(), "corpus", "projects", "binsreg-nppackages", "files", "stata",
    "binsreg_simdata.dta"
  )
  skip_if_not(file.exists(dta_path), "binsreg corpus project not present")
  workdir <- tempfile("dodo-binsreg-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  expect_dta_roundtrip(dta_path, workdir)
})

test_that("corpus: binsreg illustration and simulation scripts (blocked on mlib/program syntax)", {
  prog <- file.path(
    repo_root(), "corpus", "projects", "binsreg-nppackages", "files", "stata",
    "binsreg.ado"
  )
  skip_if_not(file.exists(prog), "binsreg corpus project not present")
  skip(paste(
    "blocked on Meta .mlib loading and binsreg.ado program/matrix syntax",
    "(unexpected '}' at statement 90); see docs/roadmap.md"
  ))
})

test_that("corpus: walking-the-green-line datasets round-trip through Dodo", {
  data_dir <- file.path(
    repo_root(), "corpus", "projects", "walking-green-line-frarent", "files",
    "data", "raw_data"
  )
  skip_if_not(dir.exists(data_dir), "walking-green-line corpus project not present")
  files <- sort(list.files(data_dir, pattern = "\\.dta$", full.names = TRUE))
  expect_equal(length(files), 7L)
  workdir <- tempfile("dodo-green-line-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip(path, workdir)
  }

  mata_files <- list.files(
    file.path(repo_root(), "corpus", "projects", "walking-green-line-frarent", "files", "stata_packages"),
    pattern = "\\.mata$", recursive = TRUE, full.names = TRUE
  )
  expect_equal(length(mata_files), 15L)
})

test_that("corpus: walking-the-green-line replication scripts (blocked on bundled commands)", {
  master <- file.path(
    repo_root(), "corpus", "projects", "walking-green-line-frarent", "files",
    "scripts", "00_master.do"
  )
  skip_if_not(file.exists(master), "walking-green-line corpus project not present")
  skip(paste(
    "blocked on bundled csdid/ppmlhdfe/reghdfe/ftools commands,",
    "C plugins, and .mlib/Mata features; see docs/roadmap.md"
  ))
})

test_that("corpus: stata-binscatter2 functionality checks (blocked on gtools C plugins)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "stata-binscatter2-mdroste", "files",
    "benchmarks", "check_functionality.do"
  )
  skip_if_not(file.exists(script), "stata-binscatter2 corpus project not present")
  skip(paste(
    "blocked on gtools C plugins/Mata internals and binscatter dependency;",
    "benchmark reference logs are check_speed.log and benchmarks/benchmark_log.smcl;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: DiD_Intro 0_stata_Make_data.do matches R/read.csv oracle and saves 28644x30 dta", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "DiD_Intro-benyimr", "files"
  )
  csv_path <- file.path(proj, "data", "county_mortality_data.csv")
  script_path <- file.path(proj, "scripts", "Stata", "0_stata_Make_data.do")
  skip_if_not(
    file.exists(csv_path) && file.exists(script_path),
    "DiD_Intro corpus project not present"
  )

  # Independent R read.csv oracle on the RFC-4180 CSV with quoted embedded newlines.
  raw_df <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
  expect_equal(nrow(raw_df), 31843L)
  expect_equal(sum(is.na(raw_df$yaca)), 9789L)

  workdir <- tempfile("dodo-did-intro-0-")
  dir.create(file.path(workdir, "data"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(csv_path, file.path(workdir, "data", "county_mortality_data.csv"))

  driver <- file.path(workdir, "run_0.do")
  writeLines(c(
    sprintf('cd "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('do "%s"', normalizePath(script_path, winslash = "/"))
  ), driver)
  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  out_dta <- file.path(workdir, "data", "did_jel_aca_replication_data.dta")
  expect_true(file.exists(out_dta))
  cleaned <- haven::read_dta(out_dta)
  expect_equal(nrow(cleaned), 28644L)
  expect_equal(ncol(cleaned), 30L)
})

test_that("corpus: DiD_Intro Adoption Table 1 matches author-published Stata TeX table", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "DiD_Intro-benyimr", "files"
  )
  csv_path <- file.path(proj, "data", "county_mortality_data.csv")
  make_script <- file.path(proj, "scripts", "Stata", "0_stata_Make_data.do")
  table_script <- file.path(proj, "scripts", "Stata", "1_stata_adoption_table.do")
  table_path <- file.path(proj, "tables", "table1_stata.tex")
  skip_if_not(
    file.exists(csv_path) && file.exists(make_script) &&
      file.exists(table_script) && file.exists(table_path),
    "DiD_Intro corpus project not present"
  )

  # Parse ground-truth 9 rows x 3 shares from published tables/table1_stata.tex.
  parse_tex_rows <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    data_lines <- grep("&.*&.*&.*&", lines, value = TRUE)
    data_lines <- data_lines[!grepl("^Expansion Year", data_lines)]
    do.call(rbind, lapply(data_lines, function(ln) {
      clean <- sub("\\\\\\\\.*$", "", ln)
      parts <- trimws(strsplit(clean, "&", fixed = TRUE)[[1]])
      data.frame(
        adopt = parts[1],
        state_share = parts[3],
        county_share = parts[4],
        pop_share = parts[5],
        stringsAsFactors = FALSE
      )
    }))
  }
  gt <- parse_tex_rows(table_path)
  expect_equal(nrow(gt), 9L)

  workdir <- tempfile("dodo-did-intro-1-")
  dir.create(file.path(workdir, "data"), recursive = TRUE)
  dir.create(file.path(workdir, "tables"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(csv_path, file.path(workdir, "data", "county_mortality_data.csv"))

  driver <- file.path(workdir, "run_1.do")
  writeLines(c(
    sprintf('cd "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('do "%s"', normalizePath(make_script, winslash = "/")),
    sprintf('do "%s"', normalizePath(table_script, winslash = "/"))
  ), driver)
  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  gen_tex <- file.path(workdir, "tables", "table1_stata.tex")
  expect_true(file.exists(gen_tex))
  got <- parse_tex_rows(gen_tex)
  expect_equal(got, gt)
})

test_that("corpus: DiD_Intro 2x2/2xT/GxT/event-study scripts (blocked on Did packages)", {
  script_dir <- file.path(
    repo_root(), "corpus", "projects", "DiD_Intro-benyimr", "files",
    "scripts", "Stata"
  )
  skip_if_not(dir.exists(script_dir), "DiD_Intro corpus project not present")
  skip(paste(
    "blocked on csdid/drdid/honestdid/coefplot/regsave packages installed via",
    "net install and on Stata .tex/file/macro features; see docs/roadmap.md"
  ))
})

test_that("corpus: qcheck testqcheckstatic.dta round-trips through Dodo", {
  dta_path <- file.path(
    repo_root(), "corpus", "projects", "qcheck-worldbank", "files",
    "testqcheckstatic.dta"
  )
  skip_if_not(file.exists(dta_path), "qcheck corpus project not present")
  workdir <- tempfile("dodo-qcheck-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  expect_dta_roundtrip(dta_path, workdir)
})

test_that("corpus: qcheck commands against testqcheckstatic.dta and workbook (blocked)", {
  ado <- file.path(
    repo_root(), "corpus", "projects", "qcheck-worldbank", "files", "qcheckstatic.ado"
  )
  workbook <- file.path(
    repo_root(), "corpus", "projects", "qcheck-worldbank", "files", "qcheck_NNN.xlsx"
  )
  skip_if_not(file.exists(ado) && file.exists(workbook), "qcheck corpus project not present")
  skip(paste(
    "examples/exampledofile.do references external household datatest/ files and",
    "Windows paths; qcheckstatic/qcheck Excel workbook workflow needs a runnable",
    "driver fixture; see docs/roadmap.md"
  ))
})
