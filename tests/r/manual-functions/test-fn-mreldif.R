# Stata 19 Functions Reference Manual - mreldif(X,Y)
test_that("fn mreldif: relative difference", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mreldif(5, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0.5)
})

