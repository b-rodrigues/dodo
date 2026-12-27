# Stata 19 Functions Reference Manual - reldif(x,y)
test_that("fn reldif: relative difference", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(reldif(5, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0.5)
})

