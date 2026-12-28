# Stata 19 Functions Reference Manual - lnigaussianden(m,a,x)
test_that("fn lnigaussianden: log inverse Gaussian density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnigaussianden(2, 3, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log(stata_igaussian_pdf(2, 3, 1.5)))
})

