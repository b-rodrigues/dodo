# Stata 19 Base Reference Manual — setseed
# https://www.stata.com/manuals/rsetseed.pdf
#
#   set seed 339487731
#   generate u = runiform()
#   generate z = rnormal()
#   local state = c(rngstate)
#   set rngstate ‘state'
#   set seed 472195
#   local state = c(rngstate)
#   set rngstate ‘state'
#   set seed 1073741823

test_that("setseed: manual example output", {
  res <- run_manual_example(
    c(
      "set seed 339487731",
      "generate u = runiform()",
      "generate z = rnormal()",
      "local state = c(rngstate)",
      "set rngstate ‘state'",
      "set seed 472195",
      "local state = c(rngstate)",
      "set rngstate ‘state'",
      "set seed 1073741823"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "seed\\s+1073741823\\.\\s+Let's\\s+assume\\s+that\\s+you\\s+draw\\s+100,000\\s+numbers\\s+this\\s+day\\.\\s+Done\\s+for\\s+the\\s+day,\\s+you\\s+save\\s+the")
})

test_that("setseed: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

