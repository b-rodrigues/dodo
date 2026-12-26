# Stata 19 Base Reference Manual — setrngstream
# https://www.stata.com/manuals/rsetrngstream.pdf
#
# Covers every runnable offline example in the manual:
#   - Remarks: mt64s stream 1 matches mt64; streams 10 vs 11 produce distinct
#     independent sequences; c(rng), c(rngstream), c(rngseed_mt64s), and
#     c(rngstate) save/restore encode stream and seed
#   - Example 1: parallel bootstrap on machine1 (stream 1) & machine2 (stream 2),
#     append + bstat (exact deterministic OLS coefs/fit + stream independence &
#     reproducibility)
#   - Example 2: parallel simulate of chi2sim (rchi2(1)) on machine3 (stream 3)
#     & machine4 (stream 4), append + summarize
#   - Example 3: position within stream is preserved across stream switches and
#     reset by `clear rngstream`

test_that("setrngstream: creturn metadata, stream 1 vs mt64, and stream independence", {
  res <- run_manual_example(
    c(
      "clear all",
      "set obs 20",
      "set rng mt64",
      "set seed 12345",
      "generate u_mt64 = runiform()",
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      'display "RNG_AFTER_STREAM=" c(rng)',
      'display "STREAM_1=" c(rngstream)',
      'display "SEED_MT64S=" c(rngseed_mt64s)',
      "generate u_s1 = runiform()",
      # Manual lines 73-83: stream 10 vs stream 11 under seed 123
      "set rng mt64s",
      "set rngstream 10",
      "set seed 123",
      'display "STREAM_10=" c(rngstream)',
      "generate u_10a = runiform()",
      "set rng mt64s",
      "set rngstream 10",
      "set seed 123",
      "generate u_10b = runiform()",
      "set rng mt64s",
      "set rngstream 11",
      "set seed 123",
      'display "STREAM_11=" c(rngstream)',
      "generate u_11 = runiform()",
      "generate d_s1_mt64 = abs(u_s1 - u_mt64)",
      "generate d_10_repro = abs(u_10a - u_10b)",
      "generate d_10_11 = abs(u_10a - u_11)",
      "quietly summarize d_s1_mt64",
      'display "MAX_D_S1_MT64=" r(max)',
      "quietly summarize d_10_repro",
      'display "MAX_D_10_REPRO=" r(max)',
      "quietly summarize d_10_11",
      'display "MEAN_D_10_11=" r(mean)',
      'display "MAX_D_10_11=" r(max)',
      # Manual lines 94-103: c(rngstate) encodes stream and seed for mt64s
      "set rng mt64s",
      "set rngstream 5",
      "set seed 12345",
      "local st = c(rngstate)",
      "generate r_before = runiform()",
      "set rngstream 9",
      "set seed 99999",
      "set rngstate `st\'",
      'display "RESTORED_STREAM=" c(rngstream)',
      'display "RESTORED_SEED=" c(rngseed_mt64s)',
      "generate r_after = runiform()",
      "generate d_state = abs(r_before - r_after)",
      "quietly summarize d_state",
      'display "MAX_D_STATE=" r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "RNG_AFTER_STREAM"), "mt64s")
  expect_equal(manual_num(res, "STREAM_1"), 1)
  expect_equal(manual_num(res, "SEED_MT64S"), 12345)
  expect_equal(manual_num(res, "STREAM_10"), 10)
  expect_equal(manual_num(res, "STREAM_11"), 11)
  # Stream 1 of mt64s shares the starting point of mt64
  expect_equal(manual_num(res, "MAX_D_S1_MT64"), 0, tolerance = 1e-12)
  # Same seed + same stream is reproducible
  expect_equal(manual_num(res, "MAX_D_10_REPRO"), 0, tolerance = 1e-12)
  # Different streams with same seed MUST produce distinct sequences
  expect_gt(manual_num(res, "MEAN_D_10_11"), 0.05)
  # Restoring mt64s state restores stream, seed, and sequence position
  expect_equal(manual_num(res, "RESTORED_STREAM"), 5)
  expect_equal(manual_num(res, "RESTORED_SEED"), 12345)
  expect_equal(manual_num(res, "MAX_D_STATE"), 0, tolerance = 1e-12)
})

test_that("setrngstream: Example 1 parallel bootstrap and bstat", {
  res <- run_manual_example(
    c(
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign",
      # Re-run stream 1 with same seed to verify reproducibility
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine1_dup, replace): regress mpg weight gear foreign",
      # Machine 2: stream 2, same seed
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 2",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine2, replace): regress mpg weight gear foreign",
      # Verify reproducibility (machine1 == machine1_dup) and independence (machine1 != machine2)
      "use machine1, clear",
      "generate _idx = _n",
      "rename _b_weight w1",
      "save m1_cmp, replace",
      "use machine1_dup, clear",
      "generate _idx = _n",
      "rename _b_weight w1d",
      "merge 1:1 _idx using m1_cmp, nogenerate",
      "generate d_repro = abs(w1d - w1)",
      "quietly summarize d_repro",
      'display "BS_REPRO_MAX=" r(max)',
      "use machine2, clear",
      "generate _idx = _n",
      "rename _b_weight w2",
      "merge 1:1 _idx using m1_cmp, nogenerate",
      "generate d_indep = abs(w2 - w1)",
      "quietly summarize d_indep",
      'display "BS_INDEP_MEAN=" r(mean)',
      'display "BS_INDEP_MAX=" r(max)',
      # Manual lines 170-174: combine machine1 and machine2 and run bstat
      "clear all",
      "use machine1",
      "append using machine2",
      "bstat"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Exact deterministic OLS fit statistics in bootstrap header (lines 121-127, 151-157)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*100")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6670")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s*=\\s*0\\.6527")
  expect_manual_output_match(res, "Root\\s+MSE\\s*=\\s*3\\.4096")
  # Exact deterministic observed OLS coefficients across machine1, machine2, and combined bstat
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.006139), tol = 1e-6, label = "obs weight")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(1.457113), tol = 1e-6, label = "obs gear_ratio")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-2.221682), tol = 1e-6, label = "obs foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(36.10135), tol = 1e-5, label = "obs _cons")
  # Combined bstat header (lines 175-177)
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*200")
  expect_manual_output_match(res, "Command:\\s+regress\\s+mpg\\s+weight\\s+gear\\s+foreign")
  # Reproducibility of stream 1 and independence of stream 1 vs stream 2
  expect_equal(manual_num(res, "BS_REPRO_MAX"), 0, tolerance = 1e-12)
  expect_gt(manual_num(res, "BS_INDEP_MAX"), 1e-4)
  expect_gt(manual_num(res, "BS_INDEP_MEAN"), 1e-4)
})

test_that("setrngstream: Example 2 parallel Monte Carlo simulation (chi2sim)", {
  res <- run_manual_example(
    c(
      "program define chi2sim, rclass",
      "    version 19",
      "    drop _all",
      "    set obs 200",
      "    tempvar z",
      "    generate `z\' = rchi2(1)",
      "    summarize `z\'",
      "    return scalar mean = r(mean)",
      "    return scalar Var = r(Var)",
      "end",
      "set rng mt64s",
      "set rngstream 3",
      "set seed 12345",
      "simulate mean=r(mean) var=r(Var), reps(500) saving(machine3, replace): chi2sim",
      "set rng mt64s",
      "set rngstream 4",
      "set seed 12345",
      "simulate mean=r(mean) var=r(Var), reps(500) saving(machine4, replace): chi2sim",
      # Check stream 3 and stream 4 draws are distinct
      "use machine3, clear",
      "generate _idx = _n",
      "rename mean m3",
      "save m3_cmp, replace",
      "use machine4, clear",
      "generate _idx = _n",
      "rename mean m4",
      "merge 1:1 _idx using m3_cmp, nogenerate",
      "generate d_m = abs(m4 - m3)",
      "quietly summarize d_m",
      'display "CHI2_INDEP_MEAN=" r(mean)',
      # Manual lines 254-258: combine machine3 and machine4
      "clear all",
      "use machine3",
      "append using machine4",
      "summarize mean var"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_gt(manual_num(res, "CHI2_INDEP_MEAN"), 0.01)
  # Theoretical for chi2(1) samples of size 200: E[mean] = 1, SD[mean] = 0.1, E[var] = 2
  # Manual lines 261-262: mean 1.00296 SD .1011507; var 2.01955 SD .5194171
  expect_manual_row_approx(res, "^\\s*mean\\s+", c(1000, 1.0, 0.1), tol = c(0, 0.03, 0.02), label = "chi2sim mean")
  expect_manual_row_approx(res, "^\\s*var\\s+", c(1000, 2.0, 0.52), tol = c(0, 0.15, 0.10), label = "chi2sim var")
})

test_that("setrngstream: Example 3 stream position preserved and clear rngstream resets", {
  res <- run_manual_example(
    c(
      "clear all",
      "set obs 10",
      "set rng mt64s",
      "set rngstream 5",
      "set seed 12345",
      "generate x = runiform() in 1/5",
      "set rngstream 6",
      "generate y = runiform()",
      "set rngstream 5",
      "replace x = runiform() in 6/10",
      "clear rngstream",
      "set rngstream 5",
      "generate z = runiform()",
      "list",
      "generate d_xz = abs(x - z)",
      "generate d_xy = abs(x - y)",
      "quietly summarize d_xz",
      'display "MAX_D_XZ=" r(max)',
      "quietly summarize d_xy",
      'display "MEAN_D_XY=" r(mean)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Manual lines 299-309: exact Stata 19 mt64s output for stream 5 (x, z) and stream 6 (y)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(0.5095264, 0.8838338, 0.5095264), tol = 1e-6, label = "obs 1")
  expect_manual_row_approx(res, "^\\s*6\\.\\s+", c(0.4837167, 0.6781911, 0.4837167), tol = 1e-6, label = "obs 6")
  expect_manual_row_approx(res, "^\\s*10\\.\\s+", c(0.9114158, 0.5634732, 0.9114158), tol = 1e-6, label = "obs 10")
  # Fundamental invariants: x == z for all 10 obs, and stream 5 != stream 6
  expect_equal(manual_num(res, "MAX_D_XZ"), 0, tolerance = 1e-12)
  expect_gt(manual_num(res, "MEAN_D_XY"), 0.05)
})
