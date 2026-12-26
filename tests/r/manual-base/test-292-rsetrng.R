# Stata 19 Base Reference Manual — setrng
# https://www.stata.com/manuals/rsetrng.pdf
#
#   set seed_mt64 482637
#   generate u = runiform_mt64()
#   local state = c(rngstate_mt64)
#   generate l = rlogistic_mt64()
#   set rngstate_mt64 ‘state'

test_that("setrng: manual example output", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 1",
      "set seed_mt64 482637",
      "generate u = runiform_mt64()",
      "local state = c(rngstate_mt64)",
      "generate l = rlogistic_mt64()",
      "set rngstate_mt64 `state'",
      "generate l2 = rlogistic_mt64()",
      "generate diff = abs(l2 - l)",
      "count if diff > 1e-12",
      'display "RNG_MISMATCH=" r(N)',
      "summarize u l l2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RNG_MISMATCH"), 0)
  expect_manual_output_match(res, "\\bu\\s*\\|?\\s+1\\b")
  expect_manual_output_match(res, "\\bl\\s*\\|?\\s+1\\b")
  expect_manual_output_match(res, "\\bl2\\s*\\|?\\s+1\\b")
})

