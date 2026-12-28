# Stata 19 Functions Reference Manual - mofd(ed)
test_that("fn mofd: monthly date containing date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mofd(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

