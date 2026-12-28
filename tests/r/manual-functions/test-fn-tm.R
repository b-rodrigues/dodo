# Stata 19 Functions Reference Manual - tm(l)
test_that("fn tm: monthly date literal", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tm(2020m1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, (2020 - 1960) * 12)
})

