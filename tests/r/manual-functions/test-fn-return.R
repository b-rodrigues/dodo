# Stata 19 Functions Reference Manual - return(name)
test_that("fn return: to-be-stored result inside rclass program", {
  res <- run_manual_example(c(
    "program define myret, rclass",
    "  return scalar ans = 42",
    "  display \"RESULT=\" + strofreal(return(ans), \"%21.17g\")",
    "end",
    "myret"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 42)
})

