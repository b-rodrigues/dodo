test_that("#delimit ; and #delimit cr work end-to-end with strings and continuations", {
  res <- run_do_string(c(
    'clear',
    '#delimit ;',
    'set obs 3;',
    'gen double x =',
    '    _n * 10;',
    'gen str20 msg = "a;b;c";',
    '#delimit cr',
    'gen double y = x + 1',
    'assert y[3] == 31',
    'assert msg[1] == "a;b;c"',
    'save "out.dta", replace'
  ))
  expect_identical(res$status, 0L, info = res$output)
  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.numeric(out$y), c(11, 21, 31))
  expect_identical(as.character(out$msg), rep("a;b;c", 3))
})

test_that("--sandbox allows in-workdir I/O and blocks escapes via .., absolute paths, and symlinks", {
  workdir <- tempfile("dodo-sandbox-")
  outside <- tempfile("dodo-outside-")
  dir.create(workdir, recursive = TRUE)
  dir.create(outside, recursive = TRUE)
  on.exit(unlink(c(workdir, outside), recursive = TRUE), add = TRUE)

  # Create a symlink inside workdir pointing to outside dir
  link_path <- file.path(workdir, "escape_link")
  file.symlink(outside, link_path)

  # 1. Valid in-sandbox workflow (including tempfile and subdir) succeeds
  s_ok <- file.path(workdir, "ok.do")
  writeLines(c(
    'clear',
    'set obs 2',
    'gen x = _n',
    'tempfile tf',
    'save "`tf\'"',
    'use "`tf\'", clear',
    'mkdir "sub"',
    'save "sub/inside.dta", replace'
  ), s_ok)
  r_ok <- run_dodo(s_ok, workdir = workdir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_identical(r_ok$status, 0L, info = r_ok$output)
  expect_true(file.exists(file.path(workdir, "sub", "inside.dta")))

  # 2. Relative .. escape is blocked
  s_dotdot <- file.path(workdir, "dotdot.do")
  writeLines(c(
    'clear',
    'set obs 1',
    'gen x = 1',
    'save "../escaped.dta", replace'
  ), s_dotdot)
  r_dd <- run_dodo(s_dotdot, workdir = workdir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_true(r_dd$status != 0L)
  expect_match(r_dd$output, "sandbox violation")

  # 3. Absolute path outside workdir is blocked
  s_abs <- file.path(workdir, "abs.do")
  writeLines(c(
    'clear',
    'set obs 1',
    'gen x = 1',
    sprintf('save "%s/escaped.dta", replace', outside)
  ), s_abs)
  r_abs <- run_dodo(s_abs, workdir = workdir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_true(r_abs$status != 0L)
  expect_match(r_abs$output, "sandbox violation")

  # 4. Symlink escape is blocked
  s_sym <- file.path(workdir, "sym.do")
  writeLines(c(
    'clear',
    'set obs 1',
    'gen x = 1',
    'save "escape_link/escaped.dta", replace'
  ), s_sym)
  r_sym <- run_dodo(s_sym, workdir = workdir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_true(r_sym$status != 0L)
  expect_match(r_sym$output, "sandbox violation")

  # 5. cd .. is blocked when ignore_cd = FALSE
  s_cd <- file.path(workdir, "cd_up.do")
  writeLines('cd ".."', s_cd)
  r_cd <- run_dodo(s_cd, workdir = workdir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_true(r_cd$status != 0L)
  expect_match(r_cd$output, "sandbox violation")
})

test_that("--max-obs and --max-loop-iters enforce resource limits", {
  workdir <- tempfile("dodo-limits-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  s_obs <- file.path(workdir, "obs.do")
  writeLines('set obs 20', s_obs)
  r_obs <- run_dodo(s_obs, workdir = workdir, extra_args = c("--max-obs", "10"))
  expect_true(r_obs$status != 0L)
  expect_match(r_obs$output, "observation limit")

  s_exp <- file.path(workdir, "exp.do")
  writeLines(c('set obs 5', 'gen x = 3', 'expand x'), s_exp)
  r_exp <- run_dodo(s_exp, workdir = workdir, extra_args = c("--max-obs", "10"))
  expect_true(r_exp$status != 0L)
  expect_match(r_exp$output, "observation limit")

  s_loop <- file.path(workdir, "loop.do")
  writeLines(c('local i = 0', 'while 1 {', 'local i = `i\' + 1', '}'), s_loop)
  r_loop <- run_dodo(s_loop, workdir = workdir, extra_args = c("--max-loop-iters", "5"))
  expect_true(r_loop$status != 0L)
  expect_match(r_loop$output, "iteration limit")
})
