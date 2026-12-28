# Stata 19 Functions Reference Manual - strrpos(s1,s2)
test_that("fn strrpos: last position of substring", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(strrpos(\"this is\", \"is\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 6)
})

