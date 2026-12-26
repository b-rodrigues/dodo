# Stata 19 Base Reference Manual — nl
# https://www.stata.com/manuals/rnl.pdf
#
#   use "production.dta"
#   summarize lnoutput, meanonly
#   local b0 = round(r(mean),.1)
#   di "b0 = ‘b0'"
#   nlcom (1/(1 + _b[/rho]))
#   use "production.dta"
#   nlces lnoutput capital labor
#   return list
#   nl ces: lnoutput capital labor

test_that("nl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"production.dta\"",
      "summarize lnoutput, meanonly",
      "local b0 = round(r(mean),.1)",
      "di \"b0 = ‘b0'\"",
      "nlcom (1/(1 + _b[/rho]))",
      "use \"production.dta\"",
      "nlces lnoutput capital labor",
      "return list",
      "nl ces: lnoutput capital labor"
    )
    , data = c("production")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+100")
  expect_manual_output_match(res, "Model\\s+91\\.144992\\s+2\\s+45\\.5724962\\s+R-squared\\s+=\\s+0\\.7563")
  expect_manual_output_match(res, "Residual\\s+29\\.365806\\s+97\\s+\\.302740263\\s+Adj\\s+R-squared\\s+=\\s+0\\.7513")
  expect_manual_output_match(res, "_nl_1\\s+\\.4189457\\s+\\.0829415\\s+5\\.05\\s+0\\.000\\s+\\.2563833\\s+\\.581508")
})

test_that("nl: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("production")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 100L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

