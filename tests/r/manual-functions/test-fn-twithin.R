# Stata 19 Functions Reference Manual - twithin(d1,d2)
test_that("fn twithin: strict time interval", {
  res <- run_manual_example(c(
    "clear",
    "set obs 3",
    "generate t = _n",
    "tsset t",
    "generate strict_t = twithin(1, 2)",
    "generate inside_t = twithin(1, 3)",
    "display \"RESULT=\" + strofreal(strict_t[2], \"%21.17g\")",
    "display \"INSIDE=\" + strofreal(inside_t[2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
  expect_fn_number(res, 1, tag = "INSIDE")
})

