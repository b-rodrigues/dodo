# Stata 19 Functions Reference Manual - qofd(ed)
test_that("fn qofd: quarterly date containing date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(qofd(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

