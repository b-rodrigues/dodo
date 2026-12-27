# Stata 19 Functions Reference Manual - dofw(ew)
test_that("fn dofw: date from week", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofw(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

