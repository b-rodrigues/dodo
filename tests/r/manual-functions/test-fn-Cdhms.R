# Stata 19 Functions Reference Manual - Cdhms(ed,h,m,s)
test_that("fn Cdhms: etC datetime from date and time", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Cdhms(0, 0, 0, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

