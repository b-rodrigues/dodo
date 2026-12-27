# Stata 19 Functions Reference Manual - betaden(a,b,x)
test_that("fn betaden: beta density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(betaden(2, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dbeta(0.4, 2, 3))
})

