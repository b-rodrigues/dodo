# Stata 19 Functions Reference Manual - comb(n,k)
test_that("fn comb: combinatorial function", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(comb(5, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, choose(5, 2))
})

