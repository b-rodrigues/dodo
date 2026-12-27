# Stata 19 Functions Reference Manual - clock(s1,s2[,Y])
test_that("fn clock: etc datetime from string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(clock(\"1/1/1960 00:00:00\", \"MDYhms\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

