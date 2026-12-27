# Stata 19 Functions Reference Manual - ustrcompareex(s1,s2,loc,st,case,cslv,norm,num,alt,fr)
test_that("fn ustrcompareex: extended Unicode comparison", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrcompareex(\"café\", \"cafe\", \"fr\", 1, -1, -1, -1, -1, -1, -1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

