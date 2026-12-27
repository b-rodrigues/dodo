# Stata 19 Functions Reference Manual - age_frac(edDOB,ed[,snl])
test_that("fn age_frac: age including fractional part", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(age_frac(dmy(15, 6, 1980), dmy(15, 6, 2020)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 40)
})

