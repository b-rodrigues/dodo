# Stata 19 Functions Reference Manual - strmatch(s1,s2)
test_that("fn strmatch: string glob match", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(strmatch(\"17.4\", \"1??4\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

