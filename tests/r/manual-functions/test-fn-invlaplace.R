# Stata 19 Functions Reference Manual - invlaplace(m,b,p)
test_that("fn invlaplace: inverse Laplace CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invlaplace(1, 2, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invlaplace(0.25, 1, 2))
})

