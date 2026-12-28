# Stata 19 Functions Reference Manual - nFtail(df1,df2,np,f)
test_that("fn nFtail: noncentral F upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nFtail(5, 10, 1, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pf(1.5, 5, 10, ncp = 1, lower.tail = FALSE))
})

