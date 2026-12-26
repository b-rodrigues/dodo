# Stata 19 Base Reference Manual — regresspostestimationtimeseries
# https://www.stata.com/manuals/rregresspostestimationtimeseries.pdf
#
#   use "klein.dta"
#   tsset yr
#   regress consump wagegovt
#   estat dwatson
#   estat durbinalt, small
#   estat bgodfrey, small
#   regress consump wagegovt L.consump L2.consump
#   estat durbinalt, small lags(1/2)
#   estat bgodfrey, small lags(1/2)

test_that("regresspostestimationtimeseries: manual example output", {
  res <- run_manual_example(
    c(
      "use \"klein.dta\"",
      "tsset yr",
      "regress consump wagegovt",
      "estat dwatson",
      "estat durbinalt, small",
      "estat bgodfrey, small",
      "regress consump wagegovt L.consump L2.consump",
      "estat durbinalt, small lags(1/2)",
      "estat bgodfrey, small lags(1/2)"
    )
    , data = c("klein")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+532\\.567711\\s+1\\s+532\\.567711\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0004")
  expect_manual_output_match(res, "Residual\\s+601\\.207167\\s+20\\s+30\\.0603584\\s+R-squared\\s+=\\s+0\\.4697")
  expect_manual_output_match(res, "wagegovt\\s+2\\.50744\\s+\\.5957173\\s+4\\.21\\s+0\\.000\\s+1\\.264796\\s+3\\.750085")
  expect_manual_output_match(res, "_cons\\s+40\\.84699\\s+3\\.192183\\s+12\\.80\\s+0\\.000\\s+34\\.18821\\s+47\\.50577")
})

test_that("regresspostestimationtimeseries: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("klein")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 22L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

