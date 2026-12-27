# Stata 19 Functions Reference Manual - gammaden(a,b,g,x)
test_that("fn gammaden: gamma density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(gammaden(2, 2, 0, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_gammaden(2, 2, 0, 1.5))
})

