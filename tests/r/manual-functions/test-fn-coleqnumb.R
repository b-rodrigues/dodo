# Stata 19 Functions Reference Manual - coleqnumb(M,s)
test_that("fn coleqnumb: column equation number", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "matrix colnames A = c1 c2",
    "matrix coleq A = eq1 eq2",
    "display \"RESULT=\" + strofreal(coleqnumb(A, \"eq2\"), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

