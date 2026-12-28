# Stata 19 Functions Reference Manual - previousleapyear(Y)
test_that("fn previousleapyear: leap year immediately before year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(previousleapyear(2021), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2020)
})

