# Stata 19 Base Reference Manual — logisticpostestimation
# https://www.stata.com/manuals/rlogisticpostestimation.pdf
#
#   use "lbw.dta"
#   logistic low age lwt i.race smoke ptl ht ui
#   predict p
#   summarize p low
#   predict r, residuals
#   summarize r, detail
#   sort r
#   list id r low p age race in -5/l
#   predict pattern, number
#   summarize pattern
#   predict d, deviance
#   summarize d, detail
#   predict rs, rstandard
#   summarize r rs
#   correlate r rs
#   predict h, hat
#   scatter h r, xline(0) ytitle("Leverage")

test_that("logisticpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "logistic low age lwt i.race smoke ptl ht ui",
      "predict p",
      "summarize p low",
      "predict r, residuals",
      "summarize r, detail",
      "sort r",
      "list id r low p age race in -5/l",
      "predict pattern, number",
      "summarize pattern",
      "predict d, deviance",
      "summarize d, detail",
      "predict rs, rstandard",
      "summarize r rs",
      "correlate r rs",
      "predict h, hat",
      "scatter h r, xline(0) ytitle(\"Leverage\")"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s+189\\s+\\.3121693\\s+\\.1913915\\s+\\.0272559\\s+\\.8391283")
  expect_manual_output_match(res, "low\\s+189\\s+\\.3121693\\s+\\.4646093\\s+0\\s+1")
  expect_manual_output_match(res, "pattern\\s+189\\s+89\\.2328\\s+53\\.16573\\s+1\\s+182")
  expect_manual_output_match(res, "r\\s+189\\s+-\\.0242299\\s+\\.9970949\\s+-2\\.283885\\s+3\\.126763")
})

test_that("logisticpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

