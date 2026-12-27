# Stata 19 Functions Reference Manual - invcauchytail(a,b,p)
test_that("fn invcauchytail: inverse Cauchy upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invcauchytail(0, 1, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qcauchy(0.5, 0, 1, lower.tail = FALSE))
})

