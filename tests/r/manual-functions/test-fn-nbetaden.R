# Stata 19 Functions Reference Manual - nbetaden(a,b,np,x)
test_that("fn nbetaden: noncentral beta density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nbetaden(2, 3, 1, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nbetaden(2, 3, 1, 0.4), tol = 1e-6)
})

