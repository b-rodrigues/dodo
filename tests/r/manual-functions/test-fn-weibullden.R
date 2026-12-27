# Stata 19 Functions Reference Manual - weibullden(a,b,x)
test_that("fn weibullden: Weibull density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(weibullden(2, 3, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_weibull_pdf(2, 3, 1.5))
})

