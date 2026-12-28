# Stata 19 Functions Reference Manual - invnibeta(a,b,np,p)
test_that("fn invnibeta: inverse noncentral beta CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnibeta(2, 3, 1, 0.3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(x) stata_nibeta(2, 3, 1, x) - 0.3, c(0, 1), tol = 1e-12)$root, tol = 1e-6)
})

