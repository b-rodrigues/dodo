# Stata 19 Functions Reference Manual - ibetatail(a,b,x)
test_that("fn ibetatail: beta upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ibetatail(2, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pbeta(0.4, 2, 3, lower.tail = FALSE))
})

