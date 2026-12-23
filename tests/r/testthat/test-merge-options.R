test_that("merge keepusing(), keep(), and assert() match Stata [D] merge", {
  workdir <- tempfile("dodo-merge-opts-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  master <- data.frame(id = c(1, 2, 3), x = c(10, 20, 30))
  using_df <- data.frame(id = c(2, 3, 4), y = c(200, 300, 400), z = c(2000, 3000, 4000))
  haven::write_dta(master, file.path(workdir, "master.dta"))
  haven::write_dta(using_df, file.path(workdir, "using.dta"))

  script <- file.path(workdir, "t1.do")
  writeLines(c(
    'use "master.dta", clear',
    'merge 1:1 id using "using.dta", keepusing(y) keep(match master) assert(1 2 3)',
    'save "out1.dta", replace'
  ), script)
  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  out1 <- haven::read_dta(file.path(workdir, "out1.dta"))
  expect_identical(names(out1), c("id", "x", "y", "_merge"))
  expect_identical(as.numeric(out1$id), c(1, 2, 3))
  expect_identical(as.numeric(haven::zap_labels(out1$`_merge`)), c(1, 3, 3))
  expect_true(is.na(out1$y[1]))
  expect_identical(as.numeric(out1$y[2:3]), c(200, 300))

  # assert(match) must fail when master-only / using-only rows exist, and leave merged dataset in memory
  script_fail <- file.path(workdir, "t2.do")
  writeLines(c(
    'use "master.dta", clear',
    'capture merge 1:1 id using "using.dta", assert(match)',
    'assert _rc != 0',
    'count',
    'assert r(N) == 4',
    'save "out2.dta", replace'
  ), script_fail)
  res2 <- run_dodo(script_fail, workdir = workdir)
  expect_identical(res2$status, 0L, info = res2$output)
})

test_that("merge update and update replace handle codes 3, 4, 5 accurately", {
  workdir <- tempfile("dodo-merge-upd-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  master <- data.frame(id = c(1, 2, 3), val = c(10, NA_real_, 30))
  using_df <- data.frame(id = c(1, 2, 3), val = c(10, 22, 99))
  haven::write_dta(master, file.path(workdir, "m.dta"))
  haven::write_dta(using_df, file.path(workdir, "u.dta"))

  # update only: id=1 -> 3 (equal), id=2 -> 4 (updated to 22), id=3 -> 5 (conflict, master kept = 30)
  s1 <- file.path(workdir, "upd.do")
  writeLines(c(
    'use "m.dta", clear',
    'merge 1:1 id using "u.dta", update',
    'save "out_upd.dta", replace'
  ), s1)
  r1 <- run_dodo(s1, workdir = workdir)
  expect_identical(r1$status, 0L, info = r1$output)
  d1 <- haven::read_dta(file.path(workdir, "out_upd.dta"))
  expect_identical(as.numeric(d1$val), c(10, 22, 30))
  expect_identical(as.numeric(haven::zap_labels(d1$`_merge`)), c(3, 4, 5))

  # update replace: id=3 conflict replaced by using value (99), _merge still 5
  s2 <- file.path(workdir, "updr.do")
  writeLines(c(
    'use "m.dta", clear',
    'merge 1:1 id using "u.dta", update replace',
    'save "out_updr.dta", replace'
  ), s2)
  r2 <- run_dodo(s2, workdir = workdir)
  expect_identical(r2$status, 0L, info = r2$output)
  d2 <- haven::read_dta(file.path(workdir, "out_updr.dta"))
  expect_identical(as.numeric(d2$val), c(10, 22, 99))
  expect_identical(as.numeric(haven::zap_labels(d2$`_merge`)), c(3, 4, 5))

  # replace without update must fail
  s3 <- file.path(workdir, "bad.do")
  writeLines(c(
    'use "m.dta", clear',
    'merge 1:1 id using "u.dta", replace'
  ), s3)
  r3 <- run_dodo(s3, workdir = workdir)
  expect_true(r3$status != 0L)
})
