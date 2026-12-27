# Stata 19 Functions Reference Manual - ustrcompare(s1,s2,loc)
test_that("fn ustrcompare: Unicode locale comparison", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrcompare(\"z\", \"ö\", \"sv\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -1)
})

