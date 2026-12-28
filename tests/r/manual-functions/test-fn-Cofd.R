# Stata 19 Functions Reference Manual - Cofd(ed)
test_that("fn Cofd: etC datetime from date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Cofd(21915), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456027000)
})

