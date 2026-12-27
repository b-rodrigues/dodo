# Stata 19 Functions Reference Manual - now()
test_that("fn now: current datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cond(now() > 0, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

