# Stata 19 Functions Reference Manual - msofminutes(m)
test_that("fn msofminutes: minutes to milliseconds", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(msofminutes(2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 120000)
})

