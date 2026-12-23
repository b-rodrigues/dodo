test_that("input ... end parses numeric, string, quoted, and missing values", {
  tmp <- tempfile("dodo-input-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_input.do")
  writeLines(c(
    'clear',
    'input int id str12 name double val',
    '1 "New York" 10.5',
    '2 Boston .',
    '3 "San Jose" 25.0',
    'end',
    'save "in_out.dta", replace'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  df <- haven::read_dta(file.path(tmp, "in_out.dta"))
  expect_equal(nrow(df), 3L)
  expect_equal(as.integer(df$id), c(1L, 2L, 3L))
  expect_equal(as.character(df$name), c("New York", "Boston", "San Jose"))
  expect_equal(as.numeric(df$val[c(1, 3)]), c(10.5, 25.0), tolerance = 1e-10)
  expect_true(is.na(df$val[2]))
})

test_that("L., L2., F., D., D2., S2. respect panel boundaries, time gaps, and work in regress", {
  tmp <- tempfile("dodo-ts-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_ts.do")
  writeLines(c(
    'clear',
    'input id t x',
    '1 1 10',
    '1 2 13',
    '1 3 19',
    '1 4 28',
    '2 1 100',
    '2 2 110',
    '2 4 140',
    'end',
    'xtset id t',
    'gen lx = L.x',
    'gen l2x = L2.x',
    'gen fx = F.x',
    'gen dx = D.x',
    'gen d2x = D2.x',
    'gen s2x = S2.x',
    'save "ts_out.dta", replace'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  df <- haven::read_dta(file.path(tmp, "ts_out.dta"))

  # Panel 1 (t = 1, 2, 3, 4; x = 10, 13, 19, 28)
  expect_true(is.na(df$lx[1]))
  expect_equal(as.numeric(df$lx[2:4]), c(10, 13, 19), tolerance = 1e-6)
  expect_true(all(is.na(df$l2x[1:2])))
  expect_equal(as.numeric(df$l2x[3:4]), c(10, 13), tolerance = 1e-6)
  expect_equal(as.numeric(df$fx[1:3]), c(13, 19, 28), tolerance = 1e-6)
  expect_true(is.na(df$fx[4]))
  # D.x = 3, 6, 9; D2.x = 3, 3; S2.x = 9, 15
  expect_equal(as.numeric(df$dx[2:4]), c(3, 6, 9), tolerance = 1e-6)
  expect_equal(as.numeric(df$d2x[3:4]), c(3, 3), tolerance = 1e-6)
  expect_equal(as.numeric(df$s2x[3:4]), c(9, 15), tolerance = 1e-6)

  # Panel 2 (t = 1, 2, 4; gap at t = 3!)
  expect_true(is.na(df$lx[5]))         # panel boundary: does NOT leak panel 1!
  expect_equal(as.numeric(df$lx[6]), 100, tolerance = 1e-6)
  expect_true(is.na(df$lx[7]))         # gap at t=3 => L.x at t=4 is missing!
  expect_equal(as.numeric(df$l2x[7]), 110, tolerance = 1e-6) # L2.x at t=4 finds t=2!
  expect_equal(as.numeric(df$s2x[7]), 30, tolerance = 1e-6)  # 140 - 110 = 30

  # Time-series regression: regress y L.y D.x
  set.seed(20260820)
  T_len <- 120
  x_s <- cumsum(rnorm(T_len))
  y_s <- numeric(T_len)
  y_s[1] <- rnorm(1)
  for (t in 2:T_len) {
    y_s[t] <- 0.5 + 0.65 * y_s[t - 1] + 1.2 * (x_s[t] - x_s[t - 1]) + rnorm(1, 0, 0.5)
  }
  df_ar <- data.frame(t = 1:T_len, x = x_s, y = y_s)
  haven::write_dta(df_ar, file.path(tmp, "ar.dta"))
  fit_r <- lm(y_s[2:T_len] ~ y_s[1:(T_len - 1)] + diff(x_s))

  s2 <- file.path(tmp, "test_ar.do")
  writeLines(c(
    'use "ar.dta", clear',
    'tsset t',
    'regress y L.y D.x',
    'display "AR_LY=" %18.10f _b[L.y]',
    'display "AR_DX=" %18.10f _b[D.x]',
    'display "AR_N=" e(N)'
  ), s2)
  r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
  expect_identical(r2$status, 0L, info = r2$output)
  out2 <- paste(r2$output, collapse = "\n")
  gv2 <- function(key) {
    m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(gv2("AR_N"), T_len - 1)
  expect_equal(gv2("AR_LY"), unname(coef(fit_r)[2]), tolerance = 1e-8)
  expect_equal(gv2("AR_DX"), unname(coef(fit_r)[3]), tolerance = 1e-8)
})

test_that("fillin and tsfill complete panel grids accurately", {
  tmp <- tempfile("dodo-fill-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_fill.do")
  writeLines(c(
    'clear',
    'input id year val',
    '1 2020 10',
    '1 2022 30',
    '2 2021 50',
    '2 2022 60',
    'end',
    'preserve',
    'fillin id year',
    'save "fillin_out.dta", replace',
    'restore',
    'xtset id year',
    'tsfill',
    'save "tsfill_out.dta", replace',
    'tsfill, full',
    'save "tsfill_full_out.dta", replace'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  f1 <- haven::read_dta(file.path(tmp, "fillin_out.dta"))
  expect_equal(nrow(f1), 6L)
  expect_equal(sum(f1$`_fillin` == 1), 2L)

  f2 <- haven::read_dta(file.path(tmp, "tsfill_out.dta"))
  # Panel 1 fills 2021 (3 rows); panel 2 has [2021,2022] (2 rows) => 5 rows total
  expect_equal(nrow(f2), 5L)

  f3 <- haven::read_dta(file.path(tmp, "tsfill_full_out.dta"))
  # Full fills [2020,2022] for both panels => 6 rows total
  expect_equal(nrow(f3), 6L)
})
