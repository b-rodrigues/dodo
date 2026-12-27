# Stata 19 Functions Reference Manual - laplacetail(m,b,x)
test_that("fn laplacetail: Laplace upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(laplacetail(1, 2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_laplace_tail(1.5, 1, 2))
})

