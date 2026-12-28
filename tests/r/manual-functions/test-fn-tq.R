# Stata 19 Functions Reference Manual - tq(l)
test_that("fn tq: quarterly date literal", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tq(2020q1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, (2020 - 1960) * 4)
})

