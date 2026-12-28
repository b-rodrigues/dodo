# Stata 19 Functions Reference Manual - yearly(s1,s2[,Y])
test_that("fn yearly: yearly date from a string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(yearly(\"2020\", \"Y\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_yearly("2020", "Y"))
})
