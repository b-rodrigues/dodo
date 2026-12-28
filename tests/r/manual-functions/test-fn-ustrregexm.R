# Stata 19 Functions Reference Manual - ustrregexm(s,re,noc)
test_that("fn ustrregexm: Unicode regex match", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrregexm(\"12345\", \"([0-9]){5}\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

