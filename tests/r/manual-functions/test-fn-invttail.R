# Stata 19 Functions Reference Manual - invttail(df,p)
test_that("fn invttail: inverse t upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invttail(5, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qt(0.25, 5, lower.tail = FALSE))
})

