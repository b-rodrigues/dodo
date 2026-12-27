# Stata 19 Functions Reference Manual - invcloglog(x)
test_that("fn invcloglog: inverse complementary log-log", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invcloglog(-0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invcloglog(-0.5))
})

