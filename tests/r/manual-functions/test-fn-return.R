# Stata 19 Functions Reference Manual - return(name)
test_that("fn return: missing to-be-stored result", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(return(foo), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_missing(res)
})

