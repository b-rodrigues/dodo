# Stata 19 Functions Reference Manual - hms(h,m,s)
test_that("fn hms: etc datetime from time", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(hms(1, 2, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3723000)
})

