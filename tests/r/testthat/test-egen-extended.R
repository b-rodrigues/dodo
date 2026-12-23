test_that("egen rowmin, rowmax, rowtotal, sd, pc, rank, group, tag match Stata [D] egen", {
  df <- data.frame(
    g = c(1, 1, 1, 2, 2, NA_real_),
    a = c(10, 20, 20, 5, NA_real_, 100),
    b = c(4, NA_real_, 30, NA_real_, NA_real_, 50)
  )
  res <- run_do_string(c(
    'use "input.dta", clear',
    'egen double rmin = rowmin(a b)',
    'egen double rmax = rowmax(a b)',
    'egen double rtot = rowtotal(a b)',
    'egen double rtotm = rowtotal(a b), missing',
    'egen double gsd = sd(a), by(g)',
    'egen double gpc = pc(a), by(g)',
    'egen double gprop = pc(a), by(g) prop',
    'egen double rk_avg = rank(a)',
    'egen double rk_fld = rank(a), field',
    'egen double rk_trk = rank(a), track',
    'egen double grp_nom = group(g)',
    'egen double grp_m = group(g), missing',
    'egen byte tg_nom = tag(g)',
    'egen byte tg_m = tag(g), missing',
    'egen double cond_mean = mean(a) if g == 1',
    'save "out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))

  expect_equal(as.numeric(out$rmin), c(4, 20, 20, 5, NA_real_, 50))
  expect_equal(as.numeric(out$rmax), c(10, 20, 30, 5, NA_real_, 100))
  expect_equal(as.numeric(out$rtot), c(14, 20, 50, 5, 0, 150))
  expect_equal(as.numeric(out$rtotm), c(14, 20, 50, 5, NA_real_, 150))

  # sd(c(10, 20, 20)) = sqrt(100/3)
  expect_equal(as.numeric(out$gsd[1:3]), rep(sd(c(10, 20, 20)), 3), tolerance = 1e-12)
  expect_true(is.na(out$gsd[4])) # only 1 non-missing in group 2

  # pc(a) in group 1: sum = 50 -> 20%, 40%, 40%
  expect_equal(as.numeric(out$gpc[1:3]), c(20, 40, 40), tolerance = 1e-12)
  expect_equal(as.numeric(out$gprop[1:3]), c(0.2, 0.4, 0.4), tolerance = 1e-12)

  # rank of a = c(10, 20, 20, 5, NA, 100):
  # sorted nonmissing: 5 (1), 10 (2), 20 (3,4 -> avg 3.5, track 3), 100 (5)
  expect_equal(as.numeric(out$rk_avg), c(2, 3.5, 3.5, 1, NA_real_, 5))
  expect_equal(as.numeric(out$rk_trk), c(2, 3, 3, 1, NA_real_, 5))
  # field (highest = 1): 100 (1), 20 (2,2), 10 (4), 5 (5)
  expect_equal(as.numeric(out$rk_fld), c(4, 2, 2, 5, NA_real_, 1))

  # group() excludes missing by default; , missing includes it
  expect_equal(as.numeric(out$grp_nom), c(1, 1, 1, 2, 2, NA_real_))
  expect_equal(as.numeric(out$grp_m), c(1, 1, 1, 2, 2, 3))

  # tag() tags first row of each non-missing group (0 for missing unless , missing)
  expect_equal(as.numeric(out$tg_nom), c(1, 0, 0, 1, 0, 0))
  expect_equal(as.numeric(out$tg_m), c(1, 0, 0, 1, 0, 1))

  # egen with if qualifier only populates selected rows
  expect_equal(as.numeric(out$cond_mean[1:3]), rep(50 / 3, 3), tolerance = 1e-12)
  expect_true(all(is.na(out$cond_mean[4:6])))
})
