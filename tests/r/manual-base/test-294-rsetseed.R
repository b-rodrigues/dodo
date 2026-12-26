# Stata 19 Base Reference Manual — setseed
# https://www.stata.com/manuals/rsetseed.pdf
#
#   set seed 339487731
#   generate u = runiform()
#   generate z = rnormal()
#   local state = c(rngstate)
#   set rngstate `state'
#   set seed 472195
#   display %17.15f runiform()
#   display %17.15f runiform()

test_that("setseed: manual example output and rngstate reproducibility", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 2",
      "set seed 339487731",
      "generate u = runiform()",
      "generate z = rnormal()",
      "local state = c(rngstate)",
      "local u_after = runiform()",
      "set rngstate `state'",
      "local u_restored = runiform()",
      'display "STATE_DIFF=" abs(`u_after\' - `u_restored\')',
      "set seed 472195",
      'display "U1=" %17.15f runiform()',
      'display "U2=" %17.15f runiform()'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "STATE_DIFF"), 0, tolerance = 1e-15)
  expect_equal(manual_num(res, "U1"), 0.713028143573182, tolerance = 1e-12)
  expect_equal(manual_num(res, "U2"), 0.920524469911484, tolerance = 1e-12)
})
