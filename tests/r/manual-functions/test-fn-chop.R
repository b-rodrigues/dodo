# Stata 19 Functions Reference Manual - chop(x,eps)
test_that("fn chop: rounds values close to integers", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(chop(2.999999999, 1e-6), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_chop(2.999999999, 1e-6))
})

