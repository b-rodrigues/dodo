# Stata 19 Functions Reference Manual - cofC(etC)
test_that("fn cofC: etc datetime from etC datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cofC(tC(01jan2020 00:00:00)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456000000)
})

