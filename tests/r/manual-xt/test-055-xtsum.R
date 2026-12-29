# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtsum
# https://www.stata.com/manuals/xtxtsum.pdf
#
# Worked example in `Remarks and examples` (dataset: `nlswork.dta`):
#   - `summarize hours`
#   - `xtsum hours` (time-varying variable) + all 13 r() scalars
#   - `xtsum birth_yr` (time-invariant variable, within sd = 0) + all 13 r() scalars

test_that("xtsum: manual example summarize and xtsum on nlswork", {
  code <- c(
    'use "nlswork.dta", clear',
    'display "SUM_START"',
    "summarize hours",
    'display "SUM_END"',
    'display "H_START"',
    "xtsum hours",
    'display "H_END"',
    'display "H_N=" r(N)',
    'display "H_n=" r(n)',
    'display "H_TBAR=" r(Tbar)',
    'display "H_MEAN=" r(mean)',
    'display "H_SD=" r(sd)',
    'display "H_MIN=" r(min)',
    'display "H_MAX=" r(max)',
    'display "H_SDB=" r(sd_b)',
    'display "H_MINB=" r(min_b)',
    'display "H_MAXB=" r(max_b)',
    'display "H_SDW=" r(sd_w)',
    'display "H_MINW=" r(min_w)',
    'display "H_MAXW=" r(max_w)',
    'display "B_START"',
    "xtsum birth_yr",
    'display "B_END"',
    'display "B_N=" r(N)',
    'display "B_n=" r(n)',
    'display "B_TBAR=" r(Tbar)',
    'display "B_MEAN=" r(mean)',
    'display "B_SD=" r(sd)',
    'display "B_MIN=" r(min)',
    'display "B_MAX=" r(max)',
    'display "B_SDB=" r(sd_b)',
    'display "B_MINB=" r(min_b)',
    'display "B_MAXB=" r(max_b)',
    'display "B_SDW=" r(sd_w)',
    'display "B_MINW=" r(min_w)',
    'display "B_MAXW=" r(max_w)'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec_sum <- manual_section(res, "SUM_START", "SUM_END")
  expect_manual_row_approx(sec_sum, "^\\s*hours\\s+(?:[|│]\\s*)?", c(28467, 36.55956, 9.869623, 1, 168), tol = 1e-4, label = "summarize hours")

  sec_h <- manual_section(res, "H_START", "H_END")
  expect_manual_row_approx(sec_h, "^\\s*hours\\s+overall\\s+", c(36.55956, 9.869623, 1, 168),          tol = 1e-4, label = "hours overall")
  expect_manual_row_approx(sec_h, ".*\\bN\\s*=\\s*", 28467, tol = 0, label = "hours N")
  expect_manual_row_approx(sec_h, "^\\s*between\\s+",         c(7.846585, 1, 83.5),                   tol = 1e-4, label = "hours between")
  expect_manual_row_approx(sec_h, ".*\\bn\\s*=\\s*", 4710, tol = 0, label = "hours n")
  expect_manual_row_approx(sec_h, "^\\s*within\\s+",          c(7.520712, -2.154726, 130.0596),       tol = 1e-4, label = "hours within")
  expect_manual_row_approx(sec_h, ".*T-bar\\s*=\\s*", 6.04395, tol = 1e-4, label = "hours T-bar")

  expect_manual_num_approx(res, "H_N", 28467, tol = 0)
  expect_manual_num_approx(res, "H_n", 4710, tol = 0)
  expect_manual_num_approx(res, "H_TBAR", 6.04395, tol = 1e-4)
  expect_manual_num_approx(res, "H_MEAN", 36.55956, tol = 1e-4)
  expect_manual_num_approx(res, "H_SD", 9.869623, tol = 1e-4)
  expect_manual_num_approx(res, "H_MIN", 1, tol = 0)
  expect_manual_num_approx(res, "H_MAX", 168, tol = 0)
  expect_manual_num_approx(res, "H_SDB", 7.846585, tol = 1e-4)
  expect_manual_num_approx(res, "H_MINB", 1, tol = 0)
  expect_manual_num_approx(res, "H_MAXB", 83.5, tol = 1e-4)
  expect_manual_num_approx(res, "H_SDW", 7.520712, tol = 1e-4)
  expect_manual_num_approx(res, "H_MINW", -2.154726, tol = 1e-4)
  expect_manual_num_approx(res, "H_MAXW", 130.0596, tol = 1e-4)

  sec_b <- manual_section(res, "B_START", "B_END")
  expect_manual_row_approx(sec_b, "^\\s*birth_yr\\s+overall\\s+", c(48.08509, 3.012837, 41, 54),      tol = 1e-4, label = "birth_yr overall")
  expect_manual_row_approx(sec_b, ".*\\bN\\s*=\\s*", 28534, tol = 0, label = "birth_yr N")
  expect_manual_row_approx(sec_b, "^\\s*between\\s+",             c(3.051795, 41, 54),                tol = 1e-4, label = "birth_yr between")
  expect_manual_row_approx(sec_b, ".*\\bn\\s*=\\s*", 4711, tol = 0, label = "birth_yr n")
  expect_manual_row_approx(sec_b, "^\\s*within\\s+",              c(0, 48.08509, 48.08509),           tol = 1e-4, label = "birth_yr within")
  expect_manual_row_approx(sec_b, ".*T-bar\\s*=\\s*", 6.05689, tol = 1e-4, label = "birth_yr T-bar")

  expect_manual_num_approx(res, "B_N", 28534, tol = 0)
  expect_manual_num_approx(res, "B_n", 4711, tol = 0)
  expect_manual_num_approx(res, "B_TBAR", 6.05689, tol = 1e-4)
  expect_manual_num_approx(res, "B_MEAN", 48.08509, tol = 1e-4)
  expect_manual_num_approx(res, "B_SD", 3.012837, tol = 1e-4)
  expect_manual_num_approx(res, "B_MIN", 41, tol = 0)
  expect_manual_num_approx(res, "B_MAX", 54, tol = 0)
  expect_manual_num_approx(res, "B_SDB", 3.051795, tol = 1e-4)
  expect_manual_num_approx(res, "B_MINB", 41, tol = 0)
  expect_manual_num_approx(res, "B_MAXB", 54, tol = 0)
  expect_manual_num_approx(res, "B_SDW", 0, tol = 1e-6)
  expect_manual_num_approx(res, "B_MINW", 48.08509, tol = 1e-4)
  expect_manual_num_approx(res, "B_MAXW", 48.08509, tol = 1e-4)
})
