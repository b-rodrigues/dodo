# Stata 19 Functions Reference Manual - _frval(frm,var,i)
test_that("fn _frval: direct frame variable value", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "frame create f2",
    "frame f2: clear",
    "frame f2: set obs 1",
    "frame f2: generate y = 42",
    "display \"RESULT=\" + strofreal(_frval(f2, y, 1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 42)
})

