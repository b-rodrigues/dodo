# Stata 19 Base Reference Manual — marginspostestimation
# https://www.stata.com/manuals/rmarginspostestimation.pdf
#
#   use "margex.dta"
#   logistic outcome sex##group age
#   margins sex, post
#   nlcom (risk_ratio: _b[1.sex] / _b[0.sex])
#   nlcom (risk_diff: _b[1.sex] - _b[0.sex])

test_that("marginspostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"margex.dta\"",
      "logistic outcome sex##group age",
      "margins sex, post",
      "nlcom (risk_ratio: _b[1.sex] / _b[0.sex])",
      "nlcom (risk_diff: _b[1.sex] - _b[0.sex])"
    )
    , data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_output_match(res, "Male\\s+\\.1600644\\s+\\.0125653\\s+12\\.74\\s+0\\.000\\s+\\.1354368\\s+\\.184692")
  expect_manual_output_match(res, "Female\\s+\\.1966902\\s+\\.0100043\\s+19\\.66\\s+0\\.000\\s+\\.1770821\\s+\\.2162983")
  expect_manual_output_match(res, "risk_ratio\\s+1\\.228819\\s+\\.1149538\\s+10\\.69\\s+0\\.000\\s+1\\.003514\\s+1\\.454124")
})

test_that("marginspostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("margex")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 3000L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

