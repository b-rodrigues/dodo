# Stata 19 Functions Reference Manual - cond(x,a,b[,c])
test_that("fn cond: conditional value", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cond(0, 10, 20), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 20)
})

