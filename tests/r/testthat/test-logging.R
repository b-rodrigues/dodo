run_dodo_logging <- function(args, workdir, input = NULL, env = character()) {
  bin <- dodo_bin()
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(workdir)
  if (length(env) > 0L) {
    eq_pos <- regexpr("=", env, fixed = TRUE)
    if (any(eq_pos < 2L)) {
      stop("env entries must be KEY=VALUE: ", paste(env, collapse = ", "))
    }
    keys <- substr(env, 1L, eq_pos - 1L)
    vals <- substr(env, eq_pos + 1L, nchar(env))
    prev <- Sys.getenv(keys, unset = NA_character_, names = TRUE)
    on.exit({
      for (k in names(prev)) {
        if (is.na(prev[[k]])) {
          Sys.unsetenv(k)
        } else {
          do.call(Sys.setenv, stats::setNames(list(prev[[k]]), k))
        }
      }
    }, add = TRUE)
    do.call(Sys.setenv, stats::setNames(as.list(vals), keys))
  }
  out_file <- tempfile("dodo-out-")
  err_file <- tempfile("dodo-err-")
  on.exit(unlink(c(out_file, err_file)), add = TRUE)
  if (is.null(input)) {
    status <- suppressWarnings(system2(
      bin,
      args = args,
      stdout = out_file,
      stderr = err_file
    ))
  } else {
    status <- suppressWarnings(system2(
      bin,
      args = args,
      input = input,
      stdout = out_file,
      stderr = err_file
    ))
  }
  stdout_lines <- if (file.exists(out_file)) readLines(out_file, warn = FALSE) else character()
  stderr_lines <- if (file.exists(err_file)) readLines(err_file, warn = FALSE) else character()
  list(
    status = as.integer(status),
    stdout = paste(stdout_lines, collapse = "\n"),
    stderr = paste(stderr_lines, collapse = "\n"),
    output = paste(c(stdout_lines, stderr_lines), collapse = "\n")
  )
}

test_that("plain-text log captures echoed commands, full output tables, headers, and footers", {
  auto_df <- data.frame(
    price = c(4099, 4749, 3799, 4816, 7827, 5788),
    mpg = c(22, 17, 22, 20, 15, 18),
    weight = c(2930, 3350, 2640, 3250, 4080, 3670),
    foreign = c(0, 0, 0, 0, 1, 1)
  )
  res <- run_do_string(
    c(
      "capture log close",
      'log using "session.log", replace text',
      'use "input.dta", clear',
      "summarize mpg weight",
      "regress price mpg weight",
      "tabulate foreign",
      "log close"
    ),
    input_df = auto_df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  log_path <- file.path(res$workdir, "session.log")
  expect_true(file.exists(log_path))
  txt <- paste(readLines(log_path, warn = FALSE), collapse = "\n")

  expect_true(grepl("name:  <unnamed>", txt, fixed = TRUE), info = txt)
  expect_true(grepl("log type:  text", txt, fixed = TRUE), info = txt)
  expect_true(grepl("opened on:", txt, fixed = TRUE), info = txt)
  expect_true(grepl("closed on:", txt, fixed = TRUE), info = txt)
  expect_false(grepl("{smcl}", txt, fixed = TRUE), info = txt)
  expect_false(grepl("24 Dec 2026, 12:00:00", txt, fixed = TRUE), info = txt)

  # Echoed commands
  expect_true(grepl('. use "input.dta", clear', txt, fixed = TRUE), info = txt)
  expect_true(grepl(". summarize mpg weight", txt, fixed = TRUE), info = txt)
  expect_true(grepl(". regress price mpg weight", txt, fixed = TRUE), info = txt)
  expect_true(grepl(". tabulate foreign", txt, fixed = TRUE), info = txt)
  expect_true(grepl(". log close", txt, fixed = TRUE), info = txt)

  # Actual command outputs (not just display!)
  expect_true(grepl("Variable\\s+Obs\\s+Mean", txt), info = txt)
  expect_true(grepl("19", txt, fixed = TRUE), info = txt)
  expect_true(grepl("3320", txt, fixed = TRUE), info = txt)
  expect_true(grepl("R-squared", txt, fixed = TRUE), info = txt)
  expect_true(grepl("Coef\\.|Coefficient", txt), info = txt)
  expect_true(grepl("foreign", txt, fixed = TRUE), info = txt)
  expect_true(grepl("Total", txt, fixed = TRUE), info = txt)

  # No duplicate opening banner in the newly opened log
  expect_equal(length(gregexpr("opened on:", txt, fixed = TRUE)[[1]]), 1L)
  expect_equal(length(gregexpr("closed on:", txt, fixed = TRUE)[[1]]), 1L)
})

test_that("log lifecycle, append, error codes, pause/resume, queries, and named logs work", {
  res <- run_do_string(
    c(
      "capture log close",
      "assert _rc == 606",
      "capture log close missinglog",
      "assert _rc == 111",
      'log using "life.log", text replace',
      'display "FIRST_PART"',
      "capture log using \"life2.log\", text replace",
      "assert _rc == 604",
      "log off",
      'assert r(status) == "off"',
      'display "PAUSED_SECRET"',
      "log query",
      'assert r(status) == "off"',
      "log on",
      'assert r(status) == "on"',
      'display "RESUMED_VISIBLE"',
      "log close",
      'assert r(status) == "off"',
      "capture log using \"life.log\", text",
      "assert _rc == 602",
      'log using "life.log", text append',
      'display "APPENDED_SECOND"',
      "log close",
      # Multiple concurrent named logs
      'log using "a.log", text replace name(alpha)',
      'log using "b.log", text replace name(beta)',
      "log query _all",
      "assert r(numlogs) == 2",
      'assert r(name1) == "alpha"',
      'assert r(name2) == "beta"',
      "log off alpha",
      'display "ONLY_BETA"',
      "log on alpha",
      'display "BOTH_LOGS"',
      "log close beta",
      'display "ONLY_ALPHA"',
      "log close _all",
      'assert r(status) == "off"',
      # Closing zero open logs with _all succeeds
      "log close _all",
      "assert r(status) == \"off\""
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  life <- paste(readLines(file.path(res$workdir, "life.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("FIRST_PART", life, fixed = TRUE))
  expect_false(grepl("PAUSED_SECRET", life, fixed = TRUE))
  expect_true(grepl("RESUMED_VISIBLE", life, fixed = TRUE))
  expect_true(grepl("APPENDED_SECOND", life, fixed = TRUE))
  expect_true(grepl("paused on:", life, fixed = TRUE))
  expect_true(grepl("resumed on:", life, fixed = TRUE))

  alpha <- paste(readLines(file.path(res$workdir, "a.log"), warn = FALSE), collapse = "\n")
  beta <- paste(readLines(file.path(res$workdir, "b.log"), warn = FALSE), collapse = "\n")
  expect_false(grepl("ONLY_BETA", alpha, fixed = TRUE))
  expect_true(grepl("BOTH_LOGS", alpha, fixed = TRUE))
  expect_true(grepl("ONLY_ALPHA", alpha, fixed = TRUE))
  expect_true(grepl("ONLY_BETA", beta, fixed = TRUE))
  expect_true(grepl("BOTH_LOGS", beta, fixed = TRUE))
  expect_false(grepl("ONLY_ALPHA", beta, fixed = TRUE))
})

test_that("nomsg, set logmsg, set logtype text, suppression, errors, and @Results work", {
  res <- run_do_string(
    c(
      "set logtype text",
      'assert c(logtype) == "text"',
      "set logmsg off",
      'assert c(logmsg) == "off"',
      "log using nobanner, replace",
      'assert r(type) == "text"',
      "set obs 3",
      "gen double x = _n",
      "summarize x",
      "log close",
      "set logmsg on",
      "log using withmsg, replace msg",
      "quietly summarize x",
      "quietly {",
      '  display "QUIET_HIDDEN"',
      '  noisily display "NOISILY_SHOWN"',
      "}",
      "capture noisily nonesuchcmd",
      "assert _rc == 199",
      "capture noisily {",
      "  nonesuchblockcmd",
      "}",
      "assert _rc == 199",
      "log close",
      "log using nomsgfile.log, replace nomsg",
      'display "BODY_ONLY"',
      "log close",
      "translate @Results recovered.txt, replace"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  nb <- paste(readLines(file.path(res$workdir, "nobanner.log"), warn = FALSE), collapse = "\n")
  expect_false(grepl("opened on:", nb, fixed = TRUE))
  expect_false(grepl("closed on:", nb, fixed = TRUE))
  expect_false(grepl("{smcl}", nb, fixed = TRUE))
  expect_true(grepl("Variable\\s+Obs\\s+Mean", nb))

  nm <- paste(readLines(file.path(res$workdir, "nomsgfile.log"), warn = FALSE), collapse = "\n")
  expect_false(grepl("opened on:", nm, fixed = TRUE))
  expect_false(grepl("closed on:", nm, fixed = TRUE))
  expect_true(grepl("BODY_ONLY", nm, fixed = TRUE))

  wm <- paste(readLines(file.path(res$workdir, "withmsg.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl(". quietly summarize x", wm, fixed = TRUE), info = wm)
  expect_false(grepl("Variable\\s+Obs\\s+Mean", wm), info = wm)
  expect_false(grepl("QUIET_HIDDEN", wm, fixed = TRUE))
  expect_true(grepl("NOISILY_SHOWN", wm, fixed = TRUE))
  expect_false(grepl('. display "NOISILY_SHOWN"', wm, fixed = TRUE), info = wm)
  expect_true(grepl("command nonesuchcmd is unrecognized", wm, fixed = TRUE), info = wm)
  expect_true(grepl("command nonesuchblockcmd is unrecognized", wm, fixed = TRUE), info = wm)
  expect_equal(length(gregexpr("r(199);", wm, fixed = TRUE)[[1]]), 2L, info = wm)

  rec <- paste(readLines(file.path(res$workdir, "recovered.txt"), warn = FALSE), collapse = "\n")
  expect_true(grepl("Variable\\s+Obs\\s+Mean", rec), info = rec)
  expect_true(grepl("NOISILY_SHOWN", rec, fixed = TRUE), info = rec)
  expect_false(grepl("QUIET_HIDDEN", rec, fixed = TRUE), info = rec)

  # run vs do suppression in logs
  wd <- res$workdir
  writeLines(c('display "FROM_CHILD"'), file.path(wd, "child.do"))
  writeLines(
    c(
      'log using "dr.log", text replace',
      'do "child.do"',
      'run "child.do"',
      "log close"
    ),
    file.path(wd, "parent.do")
  )
  res2 <- run_dodo_logging(c("run", "--no-profile", "parent.do"), wd)
  expect_identical(res2$status, 0L, info = res2$output)
  dr_lines <- readLines(file.path(wd, "dr.log"), warn = FALSE)
  expect_equal(sum(dr_lines == "FROM_CHILD"), 1L, info = paste(dr_lines, collapse = "\n"))
  expect_equal(sum(dr_lines == '. display "FROM_CHILD"'), 1L, info = paste(dr_lines, collapse = "\n"))
})

test_that("cmdlog records plain top-level commands alongside full log", {
  wd <- tempfile("dodo-cmdlog-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  writeLines(c('display "NESTED_CMD"'), file.path(wd, "nested.do"))
  writeLines(
    c(
      "capture cmdlog close",
      "assert _rc == 606",
      'log using "full.log", text replace',
      "cmdlog using cmds, replace",
      'assert r(status) == "on"',
      'assert r(type) == "text"',
      "set obs 5",
      "gen double mpg = _n * 4",
      "quietly summarize mpg",
      "cmdlog off",
      'assert r(status) == "off"',
      'display "SKIPPED_BY_CMDLOG"',
      "cmdlog on",
      'do "nested.do"',
      "cmdlog close",
      'cmdlog using "replay.do", replace',
      "display 1 + 1",
      "cmdlog close",
      "log close"
    ),
    file.path(wd, "driver.do")
  )

  res <- run_dodo_logging(c("run", "--no-profile", "driver.do"), wd)
  expect_identical(res$status, 0L, info = res$output)

  cmds <- readLines(file.path(wd, "cmds.txt"), warn = FALSE)
  expect_true("set obs 5" %in% cmds, info = paste(cmds, collapse = "\n"))
  expect_true("quietly summarize mpg" %in% cmds, info = paste(cmds, collapse = "\n"))
  expect_true('do "nested.do"' %in% cmds, info = paste(cmds, collapse = "\n"))
  expect_false(any(grepl("SKIPPED_BY_CMDLOG", cmds, fixed = TRUE)))
  expect_false(any(grepl("NESTED_CMD", cmds, fixed = TRUE)))
  expect_false(any(grepl("^\\. ", cmds)))
  expect_false(any(grepl("^cmdlog ", cmds)))
  expect_false(any(grepl("opened on:", cmds, fixed = TRUE)))

  replay <- readLines(file.path(wd, "replay.do"), warn = FALSE)
  expect_identical(replay, "display 1 + 1")

  full <- paste(readLines(file.path(wd, "full.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("SKIPPED_BY_CMDLOG", full, fixed = TRUE))
  expect_false(grepl("Variable\\s+Obs\\s+Mean", full))
  expect_true(grepl("NESTED_CMD", full, fixed = TRUE))
})

test_that("dodo run streams output-only by default and supports cross-platform tee flags", {
  wd <- tempfile("dodo-tee-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  writeLines(
    c(
      "set obs 4",
      "gen double x = _n * 2",
      "summarize x"
    ),
    file.path(wd, "analysis.do")
  )

  # Default: stdout-only, NO .log file created
  r_def <- run_dodo_logging(c("run", "--no-profile", "analysis.do"), wd)
  expect_identical(r_def$status, 0L, info = r_def$output)
  expect_false(file.exists(file.path(wd, "analysis.log")))
  expect_false(grepl(". summarize x", r_def$stdout, fixed = TRUE))
  expect_true(grepl("Variable\\s+Obs\\s+Mean", r_def$stdout))

  # --log: stdout remains output-only, analysis.log gets full transcript
  r_log <- run_dodo_logging(c("run", "--no-profile", "--log", "analysis.do"), wd)
  expect_identical(r_log$status, 0L, info = r_log$output)
  expect_false(grepl(". summarize x", r_log$stdout, fixed = TRUE))
  expect_true(grepl("Variable\\s+Obs\\s+Mean", r_log$stdout))
  log_txt <- paste(readLines(file.path(wd, "analysis.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("name:  <session>", log_txt, fixed = TRUE))
  expect_true(grepl(". summarize x", log_txt, fixed = TRUE))
  expect_true(grepl("Variable\\s+Obs\\s+Mean", log_txt))
  expect_true(grepl("closed on:", log_txt, fixed = TRUE))

  # --log-file and --log-append
  r_f1 <- run_dodo_logging(c("run", "--no-profile", "--log-file", "custom.log", "-e", shQuote('display "RUN1"')), wd)
  expect_identical(r_f1$status, 0L, info = r_f1$output)
  r_f2 <- run_dodo_logging(
    c("run", "--no-profile", "--log-file", "custom.log", "--log-append", "-e", shQuote('display "RUN2"')),
    wd
  )
  expect_identical(r_f2$status, 0L, info = r_f2$output)
  custom <- paste(readLines(file.path(wd, "custom.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("RUN1", custom, fixed = TRUE))
  expect_true(grepl("RUN2", custom, fixed = TRUE))

  # --log-file respects --sandbox
  outside <- tempfile("dodo-outside-", fileext = ".log")
  on.exit(unlink(outside), add = TRUE)
  r_sb <- run_dodo_logging(
    c("run", "--no-profile", "--sandbox", "--log-file", shQuote(outside), "-e", shQuote("display 1")),
    wd
  )
  expect_true(r_sb$status != 0L)
  expect_false(file.exists(outside))

  # --no-log overrides dodo-config.toml [runtime] log = true
  writeLines(c("[runtime]", "log = true"), file.path(wd, "dodo-config.toml"))
  unlink(file.path(wd, "analysis.log"))
  r_nl <- run_dodo_logging(c("run", "--no-profile", "--no-log", "analysis.do"), wd)
  expect_identical(r_nl$status, 0L, info = r_nl$output)
  expect_false(file.exists(file.path(wd, "analysis.log")))
  unlink(file.path(wd, "dodo-config.toml"))

  # Fatal errors are recorded in the tee log with closing footer
  writeLines(c('display "BEFORE_ERR"', "not_a_real_cmd"), file.path(wd, "boom.do"))
  r_boom <- run_dodo_logging(c("run", "--no-profile", "--log", "boom.do"), wd)
  expect_true(r_boom$status != 0L)
  boom_txt <- paste(readLines(file.path(wd, "boom.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("BEFORE_ERR", boom_txt, fixed = TRUE))
  expect_true(grepl("not_a_real_cmd", boom_txt, fixed = TRUE))
  expect_true(grepl("r\\(199\\);", boom_txt))
  expect_true(grepl("closed on:", boom_txt, fixed = TRUE))
})

test_that("interactive REPL logging captures full tables without leaking chrome", {
  wd <- tempfile("dodo-repl-log-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  cmds <- c(
    'log using "repl.log", text replace',
    "cmdlog using repl_cmds.txt, replace",
    "set obs 3",
    "gen y = _n * 5",
    "summarize y",
    ".status",
    "cmdlog close",
    "log close",
    ".quit"
  )
  res <- run_dodo_logging(
    c("repl", "--no-banner", "--no-color", "--no-profile"),
    wd,
    input = cmds
  )
  expect_identical(res$status, 0L, info = res$output)

  repl_log <- paste(readLines(file.path(wd, "repl.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl(". summarize y", repl_log, fixed = TRUE), info = repl_log)
  expect_true(grepl("Variable\\s+Obs\\s+Mean", repl_log), info = repl_log)
  expect_false(grepl("dodo>", repl_log, fixed = TRUE), info = repl_log)
  expect_false(grepl("limits:", repl_log, fixed = TRUE), info = repl_log)
  expect_true(grepl("closed on:", repl_log, fixed = TRUE), info = repl_log)

  rcmds <- readLines(file.path(wd, "repl_cmds.txt"), warn = FALSE)
  expect_true("summarize y" %in% rcmds, info = paste(rcmds, collapse = "\n"))
  expect_false(any(grepl("^\\.", rcmds)))
})

test_that("profile.do auto-loads in run and repl, honors --no-profile, sandbox, and skips --framed", {
  wd <- tempfile("dodo-profile-")
  outside_dir <- tempfile("dodo-profile-out-")
  dir.create(wd, recursive = TRUE)
  dir.create(outside_dir, recursive = TRUE)
  on.exit(unlink(c(wd, outside_dir), recursive = TRUE), add = TRUE)

  writeLines(
    c(
      'global PROF_TAG "LOCAL_PROFILE"',
      'display "DATE=" c(current_date) " TIME=" c(current_time)'
    ),
    file.path(wd, "profile.do")
  )
  writeLines(
    'display "TAG=$PROF_TAG"',
    file.path(wd, "check.do")
  )

  # run loads workdir/profile.do automatically when DODO_NO_PROFILE=0
  r_run <- run_dodo_logging(c("run", "check.do"), wd, env = c("DODO_NO_PROFILE=0"))
  expect_identical(r_run$status, 0L, info = r_run$output)
  expect_true(grepl("TAG=LOCAL_PROFILE", r_run$stdout, fixed = TRUE))
  expect_true(grepl("TIME=[0-9]{2}:[0-9]{2}:[0-9]{2}", r_run$stdout))

  # --no-profile skips profile.do
  r_skip <- run_dodo_logging(c("run", "--no-profile", "check.do"), wd, env = c("DODO_NO_PROFILE=0"))
  expect_identical(r_skip$status, 0L, info = r_skip$output)
  expect_true(grepl("TAG=\n|TAG=$", r_skip$stdout) || !grepl("LOCAL_PROFILE", r_skip$stdout, fixed = TRUE))

  # DODO_PROFILE env var overrides workdir/profile.do (both absolute and relative to --workdir)
  ext_prof <- file.path(outside_dir, "custom_profile.do")
  writeLines('global PROF_TAG "ENV_PROFILE"', ext_prof)
  r_env <- run_dodo_logging(
    c("run", "check.do"),
    wd,
    env = c("DODO_NO_PROFILE=0", paste0("DODO_PROFILE=", ext_prof))
  )
  expect_identical(r_env$status, 0L, info = r_env$output)
  expect_true(grepl("TAG=ENV_PROFILE", r_env$stdout, fixed = TRUE))

  dir.create(file.path(wd, "sub"), recursive = TRUE)
  writeLines('global PROF_TAG "REL_PROFILE"', file.path(wd, "sub", "rel_profile.do"))
  r_rel <- run_dodo_logging(
    c("run", "--workdir", wd, file.path(wd, "check.do")),
    outside_dir,
    env = c("DODO_NO_PROFILE=0", "DODO_PROFILE=sub/rel_profile.do")
  )
  expect_identical(r_rel$status, 0L, info = r_rel$output)
  expect_true(grepl("TAG=REL_PROFILE", r_rel$stdout, fixed = TRUE))

  # --sandbox blocks outside DODO_PROFILE (falls back to workdir/profile.do)
  r_sb <- run_dodo_logging(
    c("run", "--sandbox", "check.do"),
    wd,
    env = c("DODO_NO_PROFILE=0", paste0("DODO_PROFILE=", ext_prof))
  )
  expect_identical(r_sb$status, 0L, info = r_sb$output)
  expect_true(grepl("TAG=LOCAL_PROFILE", r_sb$stdout, fixed = TRUE))

  # --timeout-secs applies inside profile.do and -e snippets
  writeLines("while 1 {\n  local a = 1\n}", file.path(wd, "spin_profile.do"))
  r_to_prof <- run_dodo_logging(
    c("run", "--timeout-secs", "1", "check.do"),
    wd,
    env = c("DODO_NO_PROFILE=0", "DODO_PROFILE=spin_profile.do")
  )
  expect_true(r_to_prof$status != 0L)
  expect_true(grepl("timed out", r_to_prof$output, fixed = TRUE), info = r_to_prof$output)

  r_to_e <- run_dodo_logging(
    c("run", "--no-profile", "--timeout-secs", "1", "-e", shQuote("while 1 {\n  local a = 1\n}")),
    wd
  )
  expect_true(r_to_e$status != 0L)
  expect_true(grepl("timed out", r_to_e$output, fixed = TRUE), info = r_to_e$output)

  # repl auto-loads profile.do and prints `running ...` BEFORE profile output
  r_repl <- run_dodo_logging(
    c("repl", "--no-color"),
    wd,
    input = c('display "REPL=$PROF_TAG"', ".quit"),
    env = c("DODO_NO_PROFILE=0")
  )
  expect_identical(r_repl$status, 0L, info = r_repl$output)
  expect_true(grepl("REPL=LOCAL_PROFILE", r_repl$stdout, fixed = TRUE))
  pos_run <- regexpr("running ", r_repl$stdout, fixed = TRUE)[1]
  pos_date <- regexpr("DATE=", r_repl$stdout, fixed = TRUE)[1]
  expect_true(pos_run > 0L && pos_date > pos_run, info = r_repl$stdout)

  # --framed skips profile.do so __DODO_READY__ is the first line on stdout
  r_framed <- run_dodo_logging(
    c("repl", "--framed"),
    wd,
    input = c("QUIT 1"),
    env = c("DODO_NO_PROFILE=0")
  )
  expect_identical(r_framed$status, 0L, info = r_framed$output)
  first_line <- strsplit(r_framed$stdout, "\n", fixed = TRUE)[[1]][1]
  expect_true(grepl("^__DODO_READY__ v", first_line), info = r_framed$stdout)
})

test_that("review regressions: collisions, name(default), cmdlog blocks, abbreviations, r(603), framed, .run, macros, --log-append", {
  wd <- tempfile("dodo-log-reg-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  # 1. tee_log vs `log using` on same file returns r(604) without NUL corruption
  writeLines(
    c(
      'display "BEFORE_COLLIDE"',
      'capture log using "same.log", text replace',
      'display "COLLIDE_RC=" _rc',
      'display "AFTER_COLLIDE"'
    ),
    file.path(wd, "same.do")
  )
  r_same <- run_dodo_logging(c("run", "--no-profile", "--log", "same.do"), wd)
  expect_identical(r_same$status, 0L, info = r_same$output)
  expect_true(grepl("COLLIDE_RC=604", r_same$stdout, fixed = TRUE), info = r_same$output)
  raw_bytes <- readBin(file.path(wd, "same.log"), what = "raw", n = file.info(file.path(wd, "same.log"))$size)
  expect_false(as.raw(0x00) %in% raw_bytes)
  same_txt <- rawToChar(raw_bytes)
  expect_true(grepl("BEFORE_COLLIDE", same_txt, fixed = TRUE))
  expect_true(grepl("AFTER_COLLIDE", same_txt, fixed = TRUE))

  # 2. Same-file collision across named logs and cmdlog, name(default) vs unnamed, r(603), abbreviations, macro c()
  writeLines(
    c(
      'log using "u.log", t replace',
      'capture log using "u.log", t replace name(other)',
      'assert _rc == 604',
      'capture cmdlog using "u.log", replace',
      'assert _rc == 604',
      'log using "d.log", t replace name(default)',
      'log q',
      'assert r(name) == "<unnamed>"',
      'log q default',
      'assert r(name) == "default"',
      'display "ONLY_BOTH"',
      'log c',
      'assert r(name) == "<unnamed>"',
      'capture log c',
      'assert _rc == 606',
      'log c default',
      'assert r(name) == "default"',
      'capture log using "no_such_dir_xyz/bad.log", t',
      'assert _rc == 603',
      'set logtype te',
      "assert \"`c(logtype)'\" == \"text\"",
      "set logtype sm",
      "assert \"`c(logtype)'\" == \"smcl\"",
      "assert \"`c(logmsg)'\" == \"on\"",
      "assert \"`c(linesize)'\" == \"80\"",
      "assert strlen(\"`c(current_date)'\") >= 10",
      "assert strlen(\"`c(current_time)'\") == 8",
      'log using "ab.log", t replace',
      'log c',
      'log using "ab.log", t a',
      'display "ABBREV_APPENDED"',
      'log c'
    ),
    file.path(wd, "checks.do")
  )
  r_chk <- run_dodo_logging(c("run", "--no-profile", "checks.do"), wd)
  expect_identical(r_chk$status, 0L, info = r_chk$output)
  ab_txt <- paste(readLines(file.path(wd, "ab.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("ABBREV_APPENDED", ab_txt, fixed = TRUE))

  # 3. cmdlog captures compound blocks once verbatim, ignores colon-prefixed cmdlog controls, rejects bogus args
  writeLines(
    c(
      'cmdlog using "blocks.txt", replace',
      'foreach v in a b c {',
      "  display \"LOOP_`v'\"",
      '}',
      'program define mylogprog',
      '  display "IN_PROG"',
      'end',
      'quietly: cmdlog off',
      'display "WHILE_PAUSED"',
      'capture: cmdlog on',
      'display "AFTER_RESUME"',
      'capture cmdlog close bogus',
      'assert _rc == 198',
      'cmdlog q',
      'cmdlog c'
    ),
    file.path(wd, "blk.do")
  )
  r_blk <- run_dodo_logging(c("run", "--no-profile", "blk.do"), wd)
  expect_identical(r_blk$status, 0L, info = r_blk$output)
  blk_lines <- readLines(file.path(wd, "blocks.txt"), warn = FALSE)
  expect_equal(sum(grepl("^foreach v in a b c \\{", blk_lines)), 1L, info = paste(blk_lines, collapse = "\n"))
  expect_equal(sum(grepl("LOOP_`v'", blk_lines, fixed = TRUE)), 1L, info = paste(blk_lines, collapse = "\n"))
  expect_equal(sum(grepl("^program define mylogprog", blk_lines)), 1L, info = paste(blk_lines, collapse = "\n"))
  expect_false(any(grepl("WHILE_PAUSED", blk_lines, fixed = TRUE)))
  expect_false(any(grepl("cmdlog", blk_lines, fixed = TRUE)))
  expect_true(any(grepl("AFTER_RESUME", blk_lines, fixed = TRUE)))

  # 4. --framed logs uncaptured errors to open log
  sn1 <- 'log using "framed.log", text replace'
  sn2 <- "not_a_real_framed_cmd"
  sn3 <- "log close"
  framed_in <- paste0(
    sprintf("RUN %d 1\n%s\n", nchar(sn1, type = "bytes"), sn1),
    sprintf("RUN %d 2\n%s\n", nchar(sn2, type = "bytes"), sn2),
    sprintf("RUN %d 3\n%s\n", nchar(sn3, type = "bytes"), sn3),
    "QUIT 4\n"
  )
  r_fr <- run_dodo_logging(c("repl", "--framed", "--no-profile"), wd, input = framed_in)
  expect_identical(r_fr$status, 0L, info = r_fr$output)
  fr_log <- paste(readLines(file.path(wd, "framed.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("not_a_real_framed_cmd", fr_log, fixed = TRUE), info = fr_log)
  expect_true(grepl("r\\(199\\);", fr_log), info = fr_log)

  # 5. REPL `.run` captures tables into open log
  writeLines(c("set obs 3", "gen double z = _n", "summarize z"), file.path(wd, "sourced.do"))
  r_dotrun <- run_dodo_logging(
    c("repl", "--no-banner", "--no-color", "--no-profile"),
    wd,
    input = c('log using "dotrun.log", text replace', ".run sourced.do", "log close", ".quit")
  )
  expect_identical(r_dotrun$status, 0L, info = r_dotrun$output)
  dot_log <- paste(readLines(file.path(wd, "dotrun.log"), warn = FALSE), collapse = "\n")
  expect_true(grepl("Variable\\s+Obs\\s+Mean", dot_log), info = dot_log)

  # 6. --log-append implies --log and conflicts with --no-log
  writeLines('display "APPEND_STANDALONE"', file.path(wd, "app.do"))
  r_app1 <- run_dodo_logging(c("run", "--no-profile", "--log", "app.do"), wd)
  r_app2 <- run_dodo_logging(c("run", "--no-profile", "--log-append", "app.do"), wd)
  expect_identical(r_app1$status, 0L)
  expect_identical(r_app2$status, 0L)
  app_log <- paste(readLines(file.path(wd, "app.log"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr("opened on:", app_log, fixed = TRUE)[[1]]), 2L, info = app_log)
  r_conf <- run_dodo_logging(c("run", "--no-profile", "--log-append", "--no-log", "app.do"), wd)
  expect_true(r_conf$status != 0L)

  # 7. --log-append respects [runtime] log_file in dodo-config.toml
  cfg_dir <- file.path(wd, "cfg_proj")
  dir.create(cfg_dir, recursive = TRUE)
  writeLines(c("[runtime]", 'log_file = "cfg_session.log"'), file.path(cfg_dir, "dodo-config.toml"))
  writeLines('display "CFG_RUN"', file.path(cfg_dir, "script.do"))
  r_cfg1 <- run_dodo_logging(c("run", "--no-profile", "script.do"), cfg_dir)
  r_cfg2 <- run_dodo_logging(c("run", "--no-profile", "--log-append", "script.do"), cfg_dir)
  expect_identical(r_cfg1$status, 0L, info = r_cfg1$output)
  expect_identical(r_cfg2$status, 0L, info = r_cfg2$output)
  expect_false(file.exists(file.path(cfg_dir, "script.log")))
  cfg_log <- paste(readLines(file.path(cfg_dir, "cfg_session.log"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr("opened on:", cfg_log, fixed = TRUE)[[1]]), 2L, info = cfg_log)

  # 8. Compound blocks containing cmdlog controls are not written into the command log
  writeLines(
    c(
      'cmdlog using "compound_blk.txt", replace',
      'display "BEFORE_BLK"',
      'quietly {',
      '  cmdlog off',
      '}',
      'display "HIDDEN_BLK"',
      'if 1 {',
      '  cmdlog on',
      '}',
      'display "AFTER_BLK"',
      'qui cmdlog close'
    ),
    file.path(wd, "cblk.do")
  )
  r_cblk <- run_dodo_logging(c("run", "--no-profile", "cblk.do"), wd)
  expect_identical(r_cblk$status, 0L, info = r_cblk$output)
  cblk_lines <- readLines(file.path(wd, "compound_blk.txt"), warn = FALSE)
  cblk_txt <- paste(cblk_lines, collapse = "\n")
  expect_true(grepl("BEFORE_BLK", cblk_txt, fixed = TRUE), info = cblk_txt)
  expect_false(grepl("HIDDEN_BLK", cblk_txt, fixed = TRUE), info = cblk_txt)
  expect_true(grepl("AFTER_BLK", cblk_txt, fixed = TRUE), info = cblk_txt)
  expect_false(grepl("cmdlog", cblk_txt, fixed = TRUE), info = cblk_txt)
})
