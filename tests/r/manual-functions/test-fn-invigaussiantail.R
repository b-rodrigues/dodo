# Stata 19 Functions Reference Manual - invigaussiantail(m,a,p)
test_that("fn invigaussiantail: inverse inverse Gaussian upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invigaussiantail(2, 3, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invigaussian(2, 3, 0.25, tail = TRUE), tol = 1e-6)
})

