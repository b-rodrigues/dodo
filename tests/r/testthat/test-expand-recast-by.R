test_that("expand duplicates observations at end of dataset and flags copies", {
  df <- data.frame(n = c(-1, 0, 1, 2, 3, NA_real_), x = c(1, 2, 3, 4, 5, 6))
  res <- run_do_string(c(
    'use "input.dta", clear',
    'expand n, generate(dup)',
    'save "out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(nrow(out), 9L)
  expect_identical(as.numeric(out$x), c(1, 2, 3, 4, 5, 6, 4, 5, 5))
  expect_identical(as.numeric(out$dup), c(0, 0, 0, 0, 0, 0, 1, 1, 1))
})

test_that("recast protects against precision loss/truncation unless , force is given", {
  df <- data.frame(
    x = c(1.5, 2.0, NA_real_),
    y = c(10, 20, 30),
    s = c("hello", "world", "hi")
  )
  # Safe promotion/demotion succeeds
  r1 <- run_do_string(c(
    'use "input.dta", clear',
    'recast byte y',
    'recast str10 s',
    'save "out1.dta", replace'
  ), input_df = df)
  expect_identical(r1$status, 0L, info = r1$output)
  o1 <- haven::read_dta(file.path(r1$workdir, "out1.dta"))
  expect_identical(as.numeric(o1$y), c(10, 20, 30))
  expect_identical(as.character(o1$s), c("hello", "world", "hi"))

  # Lossy numeric/string recast without force leaves variable unchanged (rc 0 per [D] recast);
  # with force it coerces/truncates.
  r2 <- run_do_string(c(
    'use "input.dta", clear',
    'recast int x',
    'assert abs(x[1] - 1.5) < 1e-6',
    'recast int x, force',
    'recast str3 s',
    'assert s[1] == "hello"',
    'recast str3 s, force',
    'save "out2.dta", replace'
  ), input_df = df)
  expect_identical(r2$status, 0L, info = r2$output)
  o2 <- haven::read_dta(file.path(r2$workdir, "out2.dta"))
  expect_identical(as.numeric(o2$x), c(1, 2, NA_real_))
  expect_identical(as.character(o2$s), c("hel", "wor", "hi"))
})

test_that("by sort-order check and expanded bysort commands work accurately", {
  df <- data.frame(
    g = c(2, 1, 2, 1, 1),
    x = c(10, 1, 20, 2, 3),
    y = c(20, 2, 40, 4, 6)
  )
  # Unsorted by must fail; sorted by succeeds; bysort count/regress/drop work
  res <- run_do_string(c(
    'use "input.dta", clear',
    'capture by g: count',
    'assert _rc != 0',
    'sort g x',
    'by g: count',
    'assert r(N) == 2',
    'bys g: regress y x',
    'assert abs(_b[x] - 2) < 1e-10',
    'bys g (x): drop if _n == 1',
    'count',
    'assert r(N) == 3',
    'mkdir "sub_dir"',
    'tempname mysc',
    'scalar `mysc\' = 42',
    'assert `mysc\' == 42',
    'notes: test dataset note',
    'save "sub_dir/out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "sub_dir", "out.dta")))
})
