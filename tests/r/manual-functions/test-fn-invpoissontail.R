# Stata 19 Functions Reference Manual - invpoissontail(k,q)
test_that("fn invpoissontail: inverse Poisson upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invpoissontail(5, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(m) ppois(4, m, lower.tail = FALSE) - 0.25, c(0, 100), tol = 1e-12)$root, tol = 1e-7)
})

