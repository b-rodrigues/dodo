# Stata 19 Functions Reference Manual - clip(x,a,b)
test_that("fn clip: clips to upper bound", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(clip(5, 0, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3)
})

