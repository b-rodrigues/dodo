# Stata 19 Functions Reference Manual - tC(l)
test_that("fn tC: etC datetime literal", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tC(01jan2020 00:00:00), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456027000)
})

