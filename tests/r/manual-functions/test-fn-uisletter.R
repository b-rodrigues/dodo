# Stata 19 Functions Reference Manual - uisletter(s)
test_that("fn uisletter: Unicode letter test", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(uisletter(\"a\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

