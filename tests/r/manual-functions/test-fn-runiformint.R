# Stata 19 Functions Reference Manual - runiformint(a,b)
test_that("fn runiformint: uniform integer variate in range", {
  res <- run_manual_example(c(
    "set seed 12345",
    "display \"RESULT=\" + strofreal(cond(runiformint(2, 5) >= 2 & runiformint(2, 5) <= 5 & floor(runiformint(2, 5)) == runiformint(2, 5), 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

