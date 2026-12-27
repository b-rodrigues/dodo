# Stata 19 Functions Reference Manual - lnlaplaceden(m,b,x)
test_that("fn lnlaplaceden: log Laplace density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnlaplaceden(1, 2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log(stata_laplace_pdf(1.5, 1, 2)))
})

