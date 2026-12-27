# Stata 19 Functions Reference Manual - Clockdiff(etC1,etC2,su)
test_that("fn Clockdiff: etC datetime difference rounded down", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Clockdiff(0, 5400000, \"hour\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

