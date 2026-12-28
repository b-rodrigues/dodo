# Stata 19 Functions Reference Manual - invnttail(df,np,p)
test_that("fn invnttail: inverse noncentral t upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnttail(5, 1, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(t) pt(t, 5, ncp = 1, lower.tail = FALSE) - 0.25, c(-50, 50), tol = 1e-12)$root, tol = 1e-7)
})

