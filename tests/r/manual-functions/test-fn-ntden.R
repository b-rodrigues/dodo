# Stata 19 Functions Reference Manual - ntden(df,np,t)
test_that("fn ntden: noncentral t density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ntden(5, 1, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_ntden(5, 1, 0.5), tol = 1e-6)
})

