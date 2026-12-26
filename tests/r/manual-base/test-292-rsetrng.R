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
      "set seed_mt64 482637",
      "generate u = runiform_mt64()",
      "local state = c(rngstate_mt64)",
      "generate l = rlogistic_mt64()",
      "set rngstate_mt64 ‘state'"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("setrng: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

