# Stata 19 Functions Reference Manual - dofm(em)
test_that("fn dofm: date from month", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofm(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

