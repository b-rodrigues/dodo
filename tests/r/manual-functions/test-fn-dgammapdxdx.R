# Stata 19 Functions Reference Manual - dgammapdxdx(a,x)
test_that("fn dgammapdxdx: second gamma CDF derivative wrt x", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dgammapdxdx(2.5, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_dgammapdxdx(2.5, 1.5), tol = 1e-8)
})

