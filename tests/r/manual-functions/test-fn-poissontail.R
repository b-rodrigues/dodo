# Stata 19 Functions Reference Manual - poissontail(m,k)
test_that("fn poissontail: Poisson upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(poissontail(3, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_poisson_tail(3, 2))
})

