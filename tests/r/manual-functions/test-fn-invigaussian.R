# Stata 19 Functions Reference Manual - invigaussian(m,a,p)
test_that("fn invigaussian: inverse inverse Gaussian CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invigaussian(2, 3, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invigaussian(2, 3, 0.25), tol = 1e-6)
})

