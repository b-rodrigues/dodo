# Stata 19 Functions Reference Manual - acos(x)
test_that("fn acos: inverse cosine in radians", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(acos(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, acos(0.5))
})

