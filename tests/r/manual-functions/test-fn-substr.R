# Stata 19 Functions Reference Manual - substr(s,n1,n2)
test_that("fn substr: ASCII substring", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + substr(\"abcdef\", -3, 2) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "de")
})

