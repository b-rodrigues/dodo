# Stata 19 Functions Reference Manual - mdyhms(M,D,Y,h,m,s)
test_that("fn mdyhms: datetime from components", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mdyhms(1, 1, 1960, 0, 0, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

