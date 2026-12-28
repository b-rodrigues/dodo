# Stata 19 Functions Reference Manual - invchi2tail(df,p)
test_that("fn invchi2tail: inverse chi-squared upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invchi2tail(5, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qchisq(0.25, 5, lower.tail = FALSE))
})

