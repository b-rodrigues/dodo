# Stata 19 Functions Reference Manual - year(ed)
test_that("fn year: numeric year of a Stata date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(year(dmy(15, 6, 1980)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_year(stata_td("1980-06-15")))
})
