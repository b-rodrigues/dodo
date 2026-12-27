# Stata 19 Functions Reference Manual - runiform()
test_that("fn runiform: uniform variate in (0,1)", {
  res <- run_manual_example(c(
    "set seed 12345",
    "display \"RESULT=\" + strofreal(cond(runiform() > 0 & runiform() < 1, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

