# Stata 19 Functions Reference Manual - s(name)
test_that("fn s: missing stored s-class result", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(s(foo), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_missing(res)
})

