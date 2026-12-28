# Stata 19 Functions Reference Manual - invnormal(p)
test_that("fn invnormal: inverse standard normal CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnormal(0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qnorm(0.25))
})

