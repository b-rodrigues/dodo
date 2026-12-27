# Stata 19 Functions Reference Manual - dofC(etC)
test_that("fn dofC: date from etC datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofC(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

