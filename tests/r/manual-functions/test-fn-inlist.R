# Stata 19 Functions Reference Manual - inlist(z,a,b,...)
test_that("fn inlist: membership in list", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(inlist(2, 1, 2, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

