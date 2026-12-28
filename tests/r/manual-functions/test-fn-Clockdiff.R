# Stata 19 Functions Reference Manual - Clockdiff(etC1,etC2,su)
test_that("fn Clockdiff: etC datetime difference rounded down", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Clockdiff(tC(31dec2016 23:59:00), tC(01jan2017 00:00:00), \"second\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Minute containing the 31dec2016 23:59:60 leap second has 61 seconds.
  expect_fn_number(res, 61)
})

