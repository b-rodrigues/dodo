# Stata 19 Functions Reference Manual - Chms(h,m,s)
test_that("fn Chms: etC datetime from time on 1960-01-01", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Chms(1, 2, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3723000)
})

