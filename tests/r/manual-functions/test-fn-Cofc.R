# Stata 19 Functions Reference Manual - Cofc(etc)
test_that("fn Cofc: etC datetime from etc datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Cofc(tc(01jan2020 00:00:00)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456027000)
})

