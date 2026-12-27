# Stata 19 Functions Reference Manual - ustrwordcount(s,loc)
test_that("fn ustrwordcount: number of Unicode words", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrwordcount(\"Parlez-vous français\", \"fr\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3)
})

