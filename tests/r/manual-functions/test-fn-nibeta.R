# Stata 19 Functions Reference Manual - nibeta(a,b,np,x)
test_that("fn nibeta: noncentral beta CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nibeta(2, 3, 1, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nibeta(2, 3, 1, 0.4), tol = 1e-6)
})

