# Stata 19 Functions Reference Manual - datediff(ed1,ed2,su[,snl])
test_that("fn datediff: difference in days rounded down", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(datediff(0, 30, \"day\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 30)
})

