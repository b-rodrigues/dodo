# Stata 19 Functions Reference Manual - datepart(ed,su)
test_that("fn datepart: year of date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(datepart(0, \"year\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1960)
})

