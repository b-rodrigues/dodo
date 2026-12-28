# Stata 19 Functions Reference Manual - dgammapda(a,x)
test_that("fn dgammapda: gamma CDF derivative wrt shape", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dgammapda(2.5, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_dgammapda(2.5, 1.5), tol = 1e-7)
})

