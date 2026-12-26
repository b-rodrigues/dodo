# Stata 19 Base Reference Manual — simulate
# https://www.stata.com/manuals/rsimulate.pdf
#
#   set seed 1234
#   simulate mean=r(mean) var=r(Var), reps(1000) nodots: lnsim
#   describe *
#   summarize

test_that("simulate: manual example output", {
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
      "summarize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mean\\s+float\\s+%9\\.0g\\s+r\\(mean\\)")
  expect_manual_output_match(res, "var\\s+float\\s+%9\\.0g\\s+r\\(Var\\)")
  # Approx: Monte Carlo distribution of mean/var of 100 exp(N(0,1)) draws (RNG stream differs).
  # Theoretical E[mean] = exp(0.5) ≈ 1.6487, E[var] = (e-1)*e ≈ 4.6708.
  expect_manual_row_approx(res, "^\\s*mean\\s+", c(1000, 1.630648, 0.2173062), rel_tol = 0.05, tol = 0.05, label = "sim mean")
  expect_manual_row_approx(res, "^\\s*var\\s+", c(1000, 4.60798, 4.502166), rel_tol = 0.30, tol = 0.1, label = "sim var")
})
