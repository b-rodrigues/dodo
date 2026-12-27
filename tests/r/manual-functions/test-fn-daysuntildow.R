# Stata 19 Functions Reference Manual - daysuntildow(ed,d)
test_that("fn daysuntildow: alias for daysuntilweekday", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(daysuntildow(0, \"sun\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

