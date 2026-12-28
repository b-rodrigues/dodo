# Stata 19 Functions Reference Manual - nttail(df,np,t)
test_that("fn nttail: noncentral t upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nttail(5, 1, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pt(0.5, 5, ncp = 1, lower.tail = FALSE))
})

