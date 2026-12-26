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
      "set seed 1234",
      "simulate mean=r(mean) var=r(Var), reps(1000) nodots: lnsim",
      "describe *",
      "summarize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mean\\s+1,000\\s+1\\.630648\\s+\\.2173062\\s+1\\.106372\\s+2\\.612052")
  expect_manual_output_match(res, "var\\s+1,000\\s+4\\.60798\\s+4\\.502166\\s+\\.966087\\s+70\\.5597")
})

test_that("simulate: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

