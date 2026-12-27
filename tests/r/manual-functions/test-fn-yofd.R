# Stata 19 Functions Reference Manual - yofd(ed)
test_that("fn yofd: yearly date containing a Stata date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(yofd(dmy(15, 6, 1980)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_yofd(stata_td("1980-06-15")))
})
