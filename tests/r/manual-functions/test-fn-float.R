# Stata 19 Functions Reference Manual - float(x)
test_that("fn float: round to float precision", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(float(1.1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # 1.1 rounds to 1.1000000238418579 in IEEE-754 float32 (distinct from double 1.1).
  expect_fn_number(res, 1.1000000238418579, tol = 1e-12)
})

