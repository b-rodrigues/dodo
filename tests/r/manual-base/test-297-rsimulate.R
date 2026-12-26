# Stata 19 Base Reference Manual — simulate
# https://www.stata.com/manuals/rsimulate.pdf
#
# Covers every runnable offline example in the manual:
#   - Quick start: myreg (eclass), simulate _b _se, seed()
#   - Example 1: lnsim (rclass), simulate mean=r(mean) var=r(Var), describe *, summarize
#   - Technical note: interactive lnsim + return list
#   - Example 2: truth dataset + hetero1 / hetero2 / hetero3, simulate _b _se
#   - Example 3: myratio (rclass), simulate ratio=r(ratio), summarize
#   - Technical note: bsse (nested bootstrap inside simulate) with default dots
#   - Documented options: saving(..., double replace), default exp_list for rclass/eclass,
#     seed() reproducibility

test_that("simulate: Quick start myreg (_b _se and seed reproducibility)", {
  res <- run_manual_example(
    c(
      "program myreg, eclass",
      "    drop _all",
      "    set obs 25",
      "    generate x = rnormal()",
      "    generate y = 3*x + 1 + rnormal()",
      "    regress y x",
      "end",
      "simulate _b _se, reps(1000) seed(5762) nodots: myreg",
      "describe *",
      "summarize",
      'display "NOBS=" _N',
      "quietly summarize _b_x",
      'display "BX_N=" r(N)',
      'display "BX_MEAN=" r(mean)',
      "quietly summarize _b_cons",
      'display "BC_N=" r(N)',
      'display "BC_MEAN=" r(mean)',
      "quietly summarize _se_x",
      'display "SEX_N=" r(N)',
      'display "SEX_MEAN=" r(mean)',
      "quietly summarize _se_cons",
      'display "SEC_N=" r(N)',
      'display "SEC_MEAN=" r(mean)',
      # Verify seed(5762) reproduces identical results across runs
      "quietly summarize _b_x",
      "local bx1 = r(mean)",
      "simulate _b _se, reps(1000) seed(5762) nodots: myreg",
      "quietly summarize _b_x",
      'display "REPRO_DIFF=" abs(r(mean) - `bx1\')'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Expected expanded variables from `_b _se` on `regress y x`: _b_x, _b_cons, _se_x, _se_cons
  expect_manual_output_match(res, "_b_x\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_b_cons\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_se_x\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_se_cons\\s+float\\s+%9\\.0g")
  expect_equal(manual_num(res, "NOBS"), 1000)
  expect_equal(manual_num(res, "BX_N"), 1000)
  expect_equal(manual_num(res, "BC_N"), 1000)
  expect_equal(manual_num(res, "SEX_N"), 1000)
  expect_equal(manual_num(res, "SEC_N"), 1000)
  # Honest distribution checks: y = 3*x + 1 + N(0,1), n = 25
  expect_true(abs(manual_num(res, "BX_MEAN") - 3.0) < 0.05, info = paste("BX_MEAN =", manual_tag(res, "BX_MEAN")))
  expect_true(abs(manual_num(res, "BC_MEAN") - 1.0) < 0.05, info = paste("BC_MEAN =", manual_tag(res, "BC_MEAN")))
  expect_true(manual_num(res, "SEX_MEAN") > 0.1 && manual_num(res, "SEX_MEAN") < 0.35, info = paste("SEX_MEAN =", manual_tag(res, "SEX_MEAN")))
  expect_true(manual_num(res, "SEC_MEAN") > 0.1 && manual_num(res, "SEC_MEAN") < 0.35, info = paste("SEC_MEAN =", manual_tag(res, "SEC_MEAN")))
  expect_equal(manual_num(res, "REPRO_DIFF"), 0, tolerance = 1e-12)
})

test_that("simulate: Example 1 lnsim output, legend, describe, and summarize", {
  res <- run_manual_example(
    c(
      "capture program drop lnsim",
      "program lnsim, rclass",
      "    version 19",
      "    drop _all",
      "    set obs 100",
      "    generate z = exp(rnormal())",
      "    summarize z",
      "    return scalar mean = r(mean)",
      "    return scalar Var = r(Var)",
      "end",
      "set seed 1234",
      "simulate mean=r(mean) var=r(Var), reps(1000) nodots: lnsim",
      "describe *",
      "summarize",
      "quietly summarize mean",
      "local m1 = r(mean)",
      "local s1 = r(sd)",
      # Reproducibility: seed(1234) option must match `set seed 1234`
      "simulate mean=r(mean) var=r(Var), reps(1000) seed(1234) nodots: lnsim",
      "quietly summarize mean",
      'display "SEEDOPT_DIFF=" abs(r(mean) - `m1\')',
      'display "MEAN_AVG=" r(mean)',
      'display "MEAN_SD=" r(sd)',
      "quietly summarize var",
      'display "VAR_AVG=" r(mean)',
      'display "VAR_SD=" r(sd)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Manual legend output (lines 130-132)
  expect_manual_output_match(res, "Command:\\s+lnsim")
  expect_manual_output_match(res, "mean:\\s+r\\(mean\\)")
  expect_manual_output_match(res, "var:\\s+r\\(Var\\)")
  # Manual describe * output (lines 140-141)
  expect_manual_output_match(res, "mean\\s+float\\s+%9\\.0g\\s+r\\(mean\\)")
  expect_manual_output_match(res, "var\\s+float\\s+%9\\.0g\\s+r\\(Var\\)")
  # Manual summarize structure + theoretical distribution of 100 exp(N(0,1)) draws
  # (RNG stream differs from Stata 19 mt64):
  #   E[mean] = exp(0.5) = 1.64872, SD[mean] = sqrt((e-1)*e/100) = 0.21612
  #   E[var]  = (e-1)*e  = 4.67077
  expect_manual_row_approx(res, "^\\s*mean\\s+", c(1000, 1.64872, 0.21612), rel_tol = 0.05, tol = 0.02, label = "sim mean")
  expect_manual_row_approx(res, "^\\s*var\\s+", c(1000, 4.67077), rel_tol = 0.15, tol = 0.1, label = "sim var")
  expect_equal(manual_num(res, "SEEDOPT_DIFF"), 0, tolerance = 1e-12)
})

test_that("simulate: Technical note interactive lnsim and return list", {
  res <- run_manual_example(
    c(
      "program lnsim, rclass",
      "    version 19",
      "    drop _all",
      "    set obs 100",
      "    generate z = exp(rnormal())",
      "    summarize z",
      "    return scalar mean = r(mean)",
      "    return scalar Var = r(Var)",
      "end",
      "set seed 1234",
      "lnsim",
      "return list",
      "local m1 = r(mean)",
      "local v1 = r(Var)",
      "quietly summarize z",
      'display "MATCH_M=" abs(`m1\' - r(mean))',
      'display "MATCH_V=" abs(`v1\' - r(Var))',
      "set seed 1234",
      "lnsim",
      'display "REPRO_M=" abs(r(mean) - `m1\')',
      'display "REPRO_V=" abs(r(Var) - `v1\')'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(Var\\)\\s*=")
  expect_manual_output_match(res, "r\\(mean\\)\\s*=")
  expect_equal(manual_num(res, "MATCH_M"), 0, tolerance = 1e-12)
  expect_equal(manual_num(res, "MATCH_V"), 0, tolerance = 1e-12)
  expect_equal(manual_num(res, "REPRO_M"), 0, tolerance = 1e-12)
  expect_equal(manual_num(res, "REPRO_V"), 0, tolerance = 1e-12)
})

test_that("simulate: Example 2 hetero1, hetero2, and hetero3 regression simulations", {
  res <- run_manual_example(
    c(
      "drop _all",
      "set obs 100",
      "set seed 54321",
      "generate x = rnormal()",
      "generate true_y = 1+2*x",
      "save truth",
      "program hetero1",
      "    version 19",
      "    args c",
      "    use truth, clear",
      "    generate y = true_y + (rnormal() + `c\'*x)",
      "    regress y x",
      "end",
      "program hetero2",
      "    version 19",
      "    args c",
      "    capture drop y",
      "    generate y = true_y + (rnormal() + `c\'*x)",
      "    regress y x",
      "end",
      "program hetero3",
      "    version 19",
      "    args truey x c",
      "    capture drop y",
      "    generate y = `truey\' + (rnormal() + `c\'*`x\')",
      "    regress y x",
      "end",
      # Manual line 192: simulate _b _se, reps(10000): hetero1 3
      "simulate _b _se, reps(10000) nodots: hetero1 3",
      "describe *",
      "quietly summarize _b_cons",
      'display "H1_BC_N=" r(N)',
      'display "H1_BC_MEAN=" r(mean)',
      "quietly summarize _b_x",
      'display "H1_BX_N=" r(N)',
      'display "H1_BX_MEAN=" r(mean)',
      # hetero2 reads truth once beforehand
      "use truth, clear",
      "simulate _b _se, reps(1000) nodots: hetero2 3",
      "quietly summarize _b_x",
      'display "H2_BX_N=" r(N)',
      'display "H2_BX_MEAN=" r(mean)',
      # Manual line 218: simulate _b _se, reps(10000): hetero3 true_y x 3
      "use truth, clear",
      "simulate _b _se, reps(10000) nodots: hetero3 true_y x 3",
      "quietly summarize _b_cons",
      'display "H3_BC_N=" r(N)',
      'display "H3_BC_MEAN=" r(mean)',
      "quietly summarize _b_x",
      'display "H3_BX_N=" r(N)',
      'display "H3_BX_MEAN=" r(mean)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_b_x\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_b_cons\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_se_x\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "_se_cons\\s+float\\s+%9\\.0g")
  expect_equal(manual_num(res, "H1_BC_N"), 10000)
  expect_equal(manual_num(res, "H1_BX_N"), 10000)
  expect_equal(manual_num(res, "H2_BX_N"), 1000)
  expect_equal(manual_num(res, "H3_BC_N"), 10000)
  expect_equal(manual_num(res, "H3_BX_N"), 10000)
  # True model: y = 1 + (2 + c)*x + N(0,1) with c = 3 => E[_b_cons] = 1, E[_b_x] = 5
  expect_true(abs(manual_num(res, "H1_BC_MEAN") - 1.0) < 0.03)
  expect_true(abs(manual_num(res, "H1_BX_MEAN") - 5.0) < 0.03)
  expect_true(abs(manual_num(res, "H2_BX_MEAN") - 5.0) < 0.05)
  expect_true(abs(manual_num(res, "H3_BC_MEAN") - 1.0) < 0.03)
  expect_true(abs(manual_num(res, "H3_BX_MEAN") - 5.0) < 0.03)
})

test_that("simulate: Example 3 myratio ratio of two medians", {
  res <- run_manual_example(
    c(
      "program myratio, rclass",
      "    version 19",
      "    args n1 mu1 sigma1 n2 mu2 sigma2",
      "    // generate the data",
      "    drop _all",
      "    local N = `n1\'+`n2\'",
      "    set obs `N\'",
      "    tempvar y",
      "    generate `y\' = rnormal()",
      "    replace `y\' = cond(_n<=`n1\',`mu1\'+`y\'*`sigma1\',`mu2\'+`y\'*`sigma2\')",
      "    // calculate the medians",
      "    tempname m1",
      "    summarize `y\' if _n<=`n1\', detail",
      "    scalar `m1\' = r(p50)",
      "    summarize `y\' if _n>`n1\', detail",
      "    // store the results",
      "    return scalar ratio = `m1\' / r(p50)",
      "end",
      "set seed 19192",
      "simulate ratio=r(ratio), reps(1000) nodots: myratio 5 3 1 10 3 2",
      "summarize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Command:\\s+myratio\\s+5\\s+3\\s+1\\s+10\\s+3\\s+2")
  expect_manual_output_match(res, "ratio:\\s+r\\(ratio\\)")
  # Manual: Obs 1,000, Mean 1.10875, Std. dev. .5219166 (heavy-tailed ratio of medians; RNG stream differs)
  expect_manual_row_approx(res, "^\\s*ratio\\s+", c(1000, 1.10875), rel_tol = 0.25, tol = 0.05, label = "myratio")
})

test_that("simulate: Technical note nested bootstrap (bsse) with dots", {
  res <- run_manual_example(
    c(
      "program define bsse, rclass",
      "    version 19",
      "    drop _all",
      "    set obs 100",
      "    generate x = rnormal()",
      "    tempfile bsfile",
      "    bootstrap midp=r(p50), rep(100) saving(`bsfile\'): summarize x, detail",
      "    use `bsfile\', clear",
      "    summarize midp",
      "    return scalar mean = r(mean)",
      "    return scalar sd   = r(sd)",
      "end",
      "set seed 48901",
      "simulate med=r(mean) bs_se=r(sd), reps(1000): bsse",
      "summarize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Command:\\s+bsse")
  expect_manual_output_match(res, "med:\\s+r\\(mean\\)")
  expect_manual_output_match(res, "bs_se:\\s+r\\(sd\\)")
  expect_manual_output_match(res, "Simulations\\s*\\(1,?000\\)")
  # Theoretical: median of 100 N(0,1) draws has mean 0, SD sqrt(pi/(2*100)) ≈ 0.1253.
  # Manual: med Mean -.0013359 SD .1221602; bs_se Mean .1278773 SD .0303109
  expect_manual_row_approx(res, "^\\s*med\\s+", c(1000, 0.0, 0.1253), tol = c(0, 0.03, 0.03), label = "bsse med")
  expect_manual_row_approx(res, "^\\s*bs_se\\s+", c(1000, 0.1253, 0.0303), tol = c(0, 0.03, 0.02), label = "bsse bs_se")
})

test_that("simulate: saving() option creates .dta with double storage when requested", {
  res <- run_manual_example(
    c(
      "program lnsim, rclass",
      "    version 19",
      "    drop _all",
      "    set obs 50",
      "    generate z = exp(rnormal())",
      "    summarize z",
      "    return scalar mean = r(mean)",
      "    return scalar Var = r(Var)",
      "end",
      "simulate mean=r(mean) var=r(Var), reps(25) seed(1234) nodots saving(lns_saved, replace double): lnsim",
      'display "EXISTS=" fileexists("lns_saved.dta")',
      "use lns_saved, clear",
      "describe *"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EXISTS"), 1)
  expect_manual_output_match(res, "mean\\s+double")
  expect_manual_output_match(res, "var\\s+double")
})
