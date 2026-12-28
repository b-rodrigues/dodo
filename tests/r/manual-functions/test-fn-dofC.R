# Stata 19 Functions Reference Manual - dofC(etC)
test_that("fn dofC: date from etC datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofC(tC(31dec2016 23:59:60)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # 31dec2016 is ed = 20819.
  expect_fn_number(res, 20819)
})

