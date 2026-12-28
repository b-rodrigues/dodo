# Stata 19 Functions Reference Manual - Cmdyhms(M,D,Y,h,m,s)
test_that("fn Cmdyhms: etC datetime from components", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Cmdyhms(1, 1, 2020, 0, 0, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456027000)
})

