run_dodo_raw <- function(args, workdir) {
  bin <- dodo_bin()
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(workdir)
  out <- suppressWarnings(system2(bin, args = args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  list(status = as.integer(status), output = paste(out, collapse = "\n"))
}

test_that("dodo pkg list, dodo pkg sync, and which load .ado packages as-is", {
  workdir <- tempfile("dodo-pkg-test-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  init_res <- run_dodo_raw(c("init", "--project", ".", "--name", "pkg_demo"), workdir)
  expect_identical(init_res$status, 0L, info = init_res$output)

  # Local community package with a real .ado file
  dir.create(file.path(workdir, "vendor", "mytools"), recursive = TRUE)
  writeLines(c(
    "program define mygreet",
    "  display \"hello from local package\"",
    "end"
  ), file.path(workdir, "vendor", "mytools", "mygreet.ado"))

  # Pre-synced SSC-style package under .dodo/packages/fake_ssc/f/
  dir.create(file.path(workdir, ".dodo", "packages", "fake_ssc", "f"), recursive = TRUE)
  writeLines(c(
    "program define fake_cmd",
    "  display \"hello from cached ssc package\"",
    "end"
  ), file.path(workdir, ".dodo", "packages", "fake_ssc", "f", "fake_cmd.ado"))
  writeLines("source=ssc\nfiles=1\n", file.path(workdir, ".dodo", "packages", "fake_ssc", ".synced"))

  writeLines(c(
    '[project]',
    'name = "pkg_demo"',
    'entrypoint = "do/main.do"',
    '',
    '[runtime]',
    'stata_version = "19"',
    '',
    '[packages]',
    'adopath = ["ado"]',
    '',
    '[[packages.community]]',
    'name = "mytools"',
    'source = "local"',
    'path = "vendor/mytools"',
    '',
    '[[packages.community]]',
    'name = "fake_ssc"',
    'source = "ssc"',
    '',
    '[[packages.community]]',
    'name = "disabled_pkg"',
    'source = "ssc"',
    'enabled = false'
  ), file.path(workdir, "dodo-config.toml"))

  list_res <- run_dodo_raw(c("pkg", "list"), workdir)
  expect_identical(list_res$status, 0L, info = list_res$output)
  expect_true(grepl("mytools", list_res$output, fixed = TRUE))
  expect_true(grepl("installed", list_res$output, fixed = TRUE))
  expect_true(grepl("fake_ssc", list_res$output, fixed = TRUE))
  expect_true(grepl("disabled", list_res$output, fixed = TRUE))

  sync_res <- run_dodo_raw(c("pkg", "sync"), workdir)
  expect_identical(sync_res$status, 0L, info = sync_res$output)
  expect_true(grepl("ok     mytools", sync_res$output, fixed = TRUE))
  expect_true(grepl("cached fake_ssc", sync_res$output, fixed = TRUE))
  expect_true(grepl("skip   disabled_pkg", sync_res$output, fixed = TRUE))

  writeLines(c(
    "capture which regress",
    "assert _rc == 0",
    "capture which mygreet",
    "assert _rc == 0",
    "capture which fake_cmd",
    "assert _rc == 0",
    "capture which esttab",
    "assert _rc != 0",
    "mygreet",
    "fake_cmd"
  ), file.path(workdir, "do", "main.do"))

  run_res <- run_dodo_raw(c("run"), workdir)
  expect_identical(run_res$status, 0L, info = run_res$output)
  expect_true(grepl("hello from local package", run_res$output, fixed = TRUE))
  expect_true(grepl("hello from cached ssc package", run_res$output, fixed = TRUE))
})

test_that("real unmodified SSC eststo.ado executes end-to-end when synced in .dodo/packages/estout", {
  root <- repo_root()
  estout_dir <- file.path(root, ".dodo", "packages", "estout")
  skip_if_not(dir.exists(estout_dir), ".dodo/packages/estout not synced locally")

  workdir <- tempfile("dodo-real-eststo-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  writeLines(c(
    '[project]',
    'name = "eststo_real"',
    'entrypoint = "test.do"',
    '',
    '[packages]',
    sprintf('adopath = ["%s"]', normalizePath(estout_dir, winslash = "/"))
  ), file.path(workdir, "dodo-config.toml"))

  writeLines(c(
    "clear all",
    "set obs 10",
    "gen double x = _n",
    "gen double z = mod(_n, 3)",
    "gen double y = 2 * x + 0.5 * z + 1",
    "capture which eststo",
    "assert _rc == 0",
    "eststo clear",
    "eststo m1: regress y x",
    "eststo m2: regress y x z",
    "eststo dir",
    "display \"ESTSTO_LIST: $eststo\"",
    "eststo drop m1",
    "display \"ESTSTO_AFTER_DROP: $eststo\""
  ), file.path(workdir, "test.do"))

  res <- run_dodo_raw(c("run"), workdir)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl("ESTSTO_LIST: m1 m2", res$output, fixed = TRUE))
  expect_true(grepl("(m1 dropped)", res$output, fixed = TRUE))
  expect_true(grepl("ESTSTO_AFTER_DROP: m2", res$output, fixed = TRUE))
})
