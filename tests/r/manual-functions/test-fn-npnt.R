# Stata 19 Functions Reference Manual - npnt(df,t,p)
test_that("fn npnt: noncentrality parameter for t", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(npnt(5, 0.5, 0.3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(np) pt(0.5, 5, ncp = np) - 0.3, c(0, 100), tol = 1e-12)$root, tol = 1e-6)
})

