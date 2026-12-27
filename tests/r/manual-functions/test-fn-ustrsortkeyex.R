# Stata 19 Functions Reference Manual - ustrsortkeyex(s,loc,st,case,cslv,norm,num,alt,fr)
test_that("fn ustrsortkeyex: extended Unicode sort key nonempty", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cond(strlen(ustrsortkeyex(\"abc\", \"en\", -1, -1, -1, -1, -1, -1, -1)) > 0, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

