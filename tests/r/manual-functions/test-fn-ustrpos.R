# Stata 19 Functions Reference Manual - ustrpos(s1,s2,n)
test_that("fn ustrpos: first Unicode position of substring", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrpos(\"médiane\", \"édi\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

