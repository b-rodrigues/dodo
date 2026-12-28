# Stata 19 Functions Reference Manual - ustrlen(s)
test_that("fn ustrlen: number of Unicode characters", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrlen(\"médiane\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stringi::stri_length("médiane"))
})

