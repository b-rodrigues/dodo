# Stata 19 Functions Reference Manual - indexnot(s1,s2)
test_that("fn indexnot: first char not in set", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(indexnot(\"abc\", \"ab\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3)
})

