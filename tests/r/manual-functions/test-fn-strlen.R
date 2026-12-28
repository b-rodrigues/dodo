# Stata 19 Functions Reference Manual - strlen(s)
test_that("fn strlen: byte length of string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(strlen(\"hello\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 5)
})

