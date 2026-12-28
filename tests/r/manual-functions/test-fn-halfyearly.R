# Stata 19 Functions Reference Manual - halfyearly(s1,s2[,Y])
test_that("fn halfyearly: half-yearly date from string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(halfyearly(\"2020h1\", \"YH\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, (2020 - 1960) * 2)
})

