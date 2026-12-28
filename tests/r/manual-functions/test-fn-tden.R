# Stata 19 Functions Reference Manual - tden(df,t)
test_that("fn tden: Student t density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tden(5, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dt(1.5, 5))
})

