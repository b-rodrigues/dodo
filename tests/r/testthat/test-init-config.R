test_that("dodo init --project scaffolds project and dodo run executes entrypoint from dodo-config.toml", {
  bin <- dodo_bin()
  base <- tempfile("dodo-init-")
  dir.create(base, recursive = TRUE)
  on.exit(unlink(base, recursive = TRUE), add = TRUE)

  proj <- file.path(base, "my_study")
  out_init <- system2(bin, args = c("init", "--project", proj), stdout = TRUE, stderr = TRUE)
  expect_null(attr(out_init, "status"))

  expect_true(file.exists(file.path(proj, "dodo-config.toml")))
  expect_true(file.exists(file.path(proj, "do", "main.do")))
  expect_true(dir.exists(file.path(proj, "data")))
  expect_true(dir.exists(file.path(proj, "output")))
  expect_true(dir.exists(file.path(proj, "ado")))
  expect_true(file.exists(file.path(proj, ".gitignore")))
  expect_true(file.exists(file.path(proj, "README.md")))

  # Second init without --force must fail; with --force succeeds
  out_dup <- suppressWarnings(system2(bin, args = c("init", "--project", proj), stdout = TRUE, stderr = TRUE))
  expect_true(!is.null(attr(out_dup, "status")) && attr(out_dup, "status") != 0L)
  out_force <- system2(bin, args = c("init", "--project", proj, "--force"), stdout = TRUE, stderr = TRUE)
  expect_null(attr(out_force, "status"))

  # Run `dodo run` with NO script argument inside the project directory
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(proj)
  out_run <- system2(bin, args = c("run"), stdout = TRUE, stderr = TRUE)
  expect_null(attr(out_run, "status"))
  expect_true(file.exists(file.path(proj, "output", "results.dta")))
})

test_that("dodo-config.toml runtime options, CLI override precedence, and adopath/community .ado loading work", {
  bin <- dodo_bin()
  proj <- tempfile("dodo-cfg-")
  dir.create(file.path(proj, "do"), recursive = TRUE)
  dir.create(file.path(proj, "ado"), recursive = TRUE)
  dir.create(file.path(proj, "vendor", "mypkg", "m"), recursive = TRUE)
  on.exit(unlink(proj, recursive = TRUE), add = TRUE)

  # Write a local .ado package in ado/ and a community local package in vendor/mypkg/m/
  writeLines(c(
    'program define addten, rclass',
    '    syntax anything',
    '    return scalar ans = `anything\' + 10',
    'end'
  ), file.path(proj, "ado", "addten.ado"))

  writeLines(c(
    'program define multtwo, rclass',
    '    syntax anything',
    '    return scalar ans = `anything\' * 2',
    'end'
  ), file.path(proj, "vendor", "mypkg", "m", "multtwo.ado"))

  writeLines(c(
    '[project]',
    'name = "cfg-test"',
    'entrypoint = "do/check.do"',
    '',
    '[runtime]',
    'username = "alice"',
    'allow_gui_noop = true',
    'ignore_cd = true',
    'max_obs = 50',
    '',
    '[packages]',
    'adopath = ["ado"]',
    '',
    '[[packages.community]]',
    'name = "mypkg"',
    'source = "local"',
    'path = "vendor/mypkg"',
    'enabled = true'
  ), file.path(proj, "dodo-config.toml"))

  writeLines(c(
    'version 19',
    'cd "/nonexistent/machine/path"',
    'assert c(username) == "alice"',
    'histogram x',
    'addten 5',
    'assert r(ans) == 15',
    'multtwo 7',
    'assert r(ans) == 14',
    'set obs 20'
  ), file.path(proj, "do", "check.do"))

  # Config values apply automatically
  out1 <- suppressWarnings(system2(
    bin,
    args = c("run", "--config", file.path(proj, "dodo-config.toml")),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out1, "status"))

  # CLI --max-obs 10 overrides config max_obs = 50 and triggers observation limit error
  out2 <- suppressWarnings(system2(
    bin,
    args = c("run", "--config", file.path(proj, "dodo-config.toml"), "--max-obs", "10"),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_true(!is.null(attr(out2, "status")) && attr(out2, "status") != 0L)
  expect_match(paste(out2, collapse = "\n"), "observation limit")

  # CLI --username bob overrides config username = "alice"
  writeLines('assert c(username) == "bob"', file.path(proj, "do", "check_user.do"))
  out3 <- suppressWarnings(system2(
    bin,
    args = c("run", file.path(proj, "do", "check_user.do"), "--config", file.path(proj, "dodo-config.toml"), "--username", "bob"),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out3, "status"))
})
