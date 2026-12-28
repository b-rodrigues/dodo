# Stata 19 Functions Reference Manual - maxfloat()
test_that("fn maxfloat: largest float", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(maxfloat(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1.701411733192644e+38, tol = 1e-6)
})

