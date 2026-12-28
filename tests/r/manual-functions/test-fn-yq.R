# Stata 19 Functions Reference Manual - yq(Y,Q)
test_that("fn yq: quarterly date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(yq(2020, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_yq(2020, 3))
})
