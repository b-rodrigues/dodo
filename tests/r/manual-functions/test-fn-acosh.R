# Stata 19 Functions Reference Manual - acosh(x)
test_that("fn acosh: inverse hyperbolic cosine", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(acosh(2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, acosh(2))
})

