# Stata 19 Functions Reference Manual - maxlong()
test_that("fn maxlong: largest long", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(maxlong(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2147483620)
})

