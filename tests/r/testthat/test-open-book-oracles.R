# Open-book oracle cases (The Effect, Mixtape 1st/2nd ed., What If, OpenIntro).
#
# EXECUTION check only: each case's (repaired) test.do must run to completion
# under Dodo. Numerical results are NOT compared: expected.json holds R model
# summaries in per-case shapes, and comparing them needs per-case mappings.
# Provenance of expected.json: R / independent computation, not Stata.
#
# Opt-in (slow: up to 40 s per case, datasets are large):
#   DODO_RUN_OPEN_BOOK=1 [DODO_OPEN_BOOK_FILTER=regex] \
#   [DODO_OPEN_BOOK_ORACLES=/path/to/dodo-open-book-oracles] Rscript tests/r/testthat.R
# The package (with datasets) is not committed; see open-book-oracles/README.md.

ob_pkg <- function() {
  p <- Sys.getenv("DODO_OPEN_BOOK_ORACLES",
                  file.path(path.expand("~"), ".local", "share",
                            "dodo-open-book-oracles", "dodo-open-book-oracles"))
  p
}

ob_cases <- function() {
  v <- read.csv(file.path(repo_root(), "tests", "r", "testthat", "open-book-oracles",
                          "validation.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  v$runnable <- v$original_run == "completed" | v$repaired_run == "completed"
  v
}

test_that("open-book oracle cases execute under Dodo", {
  skip_if(!nzchar(Sys.getenv("DODO_RUN_OPEN_BOOK")), "set DODO_RUN_OPEN_BOOK=1 to run")
  pkg <- ob_pkg()
  skip_if_not(dir.exists(file.path(pkg, "cases")), "open-book package not present")
  v <- ob_cases()
  flt <- Sys.getenv("DODO_OPEN_BOOK_FILTER")
  if (nzchar(flt)) v <- v[grepl(flt, v$case), ]
  failures <- character()
  for (i in seq_len(nrow(v))) {
    case <- v$case[i]
    src <- file.path(pkg, "cases", case)
    if (!dir.exists(src)) next
    wd <- tempfile("dodo-ob-")
    dir.create(wd)
    file.copy(list.files(src, full.names = TRUE), wd, recursive = TRUE)
    repo_case <- file.path(repo_root(), "tests", "r", "testthat", "open-book-oracles", case)
    file.copy(list.files(repo_case, pattern = "\\.do$", full.names = TRUE), wd, overwrite = TRUE)
    res <- run_dodo(file.path(wd, "test.do"), workdir = wd, quiet = FALSE,
                    extra_args = c("--allow-gui-noop", "--timeout-secs", "40"))
    unlink(wd, recursive = TRUE)
    ok <- identical(res$status, 0L)
    if (v$runnable[i]) {
      if (!ok) failures <- c(failures, case)
    }
    # Cases that failed originally and were not repaired are known failures;
    # they are tracked in validation.csv, not asserted here.
  }
  expect_true(length(failures) == 0L,
              info = paste("cases that failed to execute:", paste(failures, collapse = ", ")))
})
