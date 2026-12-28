# Stata 19 Functions Reference Manual - Fden(df1,df2,f)
test_that("fn Fden: F distribution density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Fden(5, 10, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, df(1.5, 5, 10))
})

