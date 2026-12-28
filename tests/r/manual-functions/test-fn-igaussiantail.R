# Stata 19 Functions Reference Manual - igaussiantail(m,a,x)
test_that("fn igaussiantail: inverse Gaussian upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(igaussiantail(2, 3, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_igaussian_tail(2, 3, 1.5), tol = 1e-7)
})

