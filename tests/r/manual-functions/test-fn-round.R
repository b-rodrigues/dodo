# Stata 19 Functions Reference Manual - round(x,y)
test_that("fn round: round to nearest integer", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(round(2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3)
})

