# Stata 19 Functions Reference Manual - previousbirthday(edDOB,ed[,snl])
test_that("fn previousbirthday: previous birthday before date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(previousbirthday(dmy(1, 1, 1980), dmy(1, 6, 2020)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_td('2020-01-01'))
})

