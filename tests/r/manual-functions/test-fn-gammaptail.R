# Stata 19 Functions Reference Manual - gammaptail(a,x)
test_that("fn gammaptail: gamma upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(gammaptail(2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_gammaptail(2, 1.5))
})

