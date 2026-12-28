# Stata 19 Functions Reference Manual - weekly(s1,s2[,Y])
test_that("fn weekly: weekly date from string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(weekly(\"2020w1\", \"YW\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, (2020 - 1960) * 52)
})

