# Stata 19 Functions Reference Manual - binormal(h,k,rho)
test_that("fn binormal: bivariate normal probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(binormal(0.5, 0.7, 0.3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_binormal(0.5, 0.7, 0.3), tol = 1e-7)
})

