# Stata 19 Functions Reference Manual - cloglog(x)
test_that("fn cloglog: complementary log-log", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cloglog(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_cloglog(0.5))
})

