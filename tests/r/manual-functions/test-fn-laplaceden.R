# Stata 19 Functions Reference Manual - laplaceden(m,b,x)
test_that("fn laplaceden: Laplace density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(laplaceden(1, 2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_laplace_pdf(1.5, 1, 2))
})

