# Stata 19 Functions Reference Manual - invFtail(df1,df2,p)
test_that("fn invFtail: inverse F upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invFtail(5, 10, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qf(0.25, 5, 10, lower.tail = FALSE))
})

