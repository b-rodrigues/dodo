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
  expect_manual_output_match(res, "mean\\s+1,000\\s+1\\.630648\\s+\\.2173062\\s+1\\.106372\\s+2\\.612052")
  expect_manual_output_match(res, "var\\s+1,000\\s+4\\.60798\\s+4\\.502166\\s+\\.966087\\s+70\\.5597")
})
