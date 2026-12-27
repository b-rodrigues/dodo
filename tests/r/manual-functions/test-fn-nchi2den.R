# Stata 19 Functions Reference Manual - nchi2den(df,np,x)
test_that("fn nchi2den: noncentral chi-squared density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nchi2den(5, 1, 2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nchi2den(5, 1, 2.5), tol = 1e-6)
})

