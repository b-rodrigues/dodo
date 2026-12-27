# Stata 19 Functions Reference Manual - inrange(z,a,b)
test_that("fn inrange: membership in range", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(inrange(2, 1, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

