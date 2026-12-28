# Stata 19 Functions Reference Manual - daily(s1,s2[,Y])
test_that("fn daily: daily date from string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(daily(\"01jan2020\", \"DMY\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_td("2020-01-01"))
})

