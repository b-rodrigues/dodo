# Stata 19 Functions Reference Manual - sign(x)
test_that("fn sign: sign of number", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(sign(-3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -1)
})

