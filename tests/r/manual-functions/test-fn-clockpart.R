# Stata 19 Functions Reference Manual - clockpart(etc,su)
test_that("fn clockpart: etc datetime time part", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(clockpart(5000, \"second\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 5)
})

