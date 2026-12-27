# Stata 19 Functions Reference Manual - mm(etc)
test_that("fn mm: minute from datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mm(hms(1, 2, 3)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

