# Stata 19 Functions Reference Manual - Clockpart(etC,su)
test_that("fn Clockpart: etC datetime time part", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Clockpart(tC(31dec2016 23:59:60), \"second\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 60)
})

