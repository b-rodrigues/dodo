# Stata 19 Functions Reference Manual - has_eprop(name)
test_that("fn has_eprop: tests e(properties) word", {
  res <- run_manual_example(c(
    "clear",
    "input y x",
    "1 1",
    "2 2",
    "4 3",
    "5 4",
    "end",
    "quietly regress y x",
    "display \"ACTIVE=\" + strofreal(has_eprop(\"b\"), \"%21.17g\")",
    "display \"RESULT=\" + strofreal(has_eprop(\"foo\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1, tag = "ACTIVE")
  expect_fn_number(res, 0)
})

