# Stata 19 Base Reference Manual — tablehypothesistests
# https://www.stata.com/manuals/rtablehypothesistests.pdf
#
#   use "nhanes2l.dta"
#   prtest diabetes, by(sex)
#   return list
#   table (command) (result), command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest diabetes, by(sex)) command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest heartatk, by(sex)) command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest highbp, by(sex)) nformat(%5.3f) style(table-right)
#   collect label levels command 1 "Diabetes" 2 "Heart attack" 3 "High BP", modify
#   collect label levels result p "p-value", modify
#   collect preview
#   sktest height weight bpdiast
#   return list
#   table (rowname) (colname), command(r(table): sktest height weight bpdiast)
#   collect label levels colname p_skew "Skewness p-value" p_kurt "Kurtosis p-value" p_chi2 "Joint p-value", modify
#   collect style cell colname[p_skew p_kurt p_chi2], nformat(%7.3f)
#   collect layout (rowname) (colname[p_skew p_kurt p_chi2])

test_that("tablehypothesistests: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "prtest diabetes, by(sex)",
      "return list",
      "table (command) (result), command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest diabetes, by(sex)) command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest heartatk, by(sex)) command(Males=r(P1) Females=r(P2) Difference=r(P_diff) r(p): prtest highbp, by(sex)) nformat(%5.3f) style(table-right)",
      "collect label levels command 1 \"Diabetes\" 2 \"Heart attack\" 3 \"High BP\", modify",
      "collect label levels result p \"p-value\", modify",
      "collect preview",
      "sktest height weight bpdiast",
      "return list",
      "table (rowname) (colname), command(r(table): sktest height weight bpdiast)",
      "collect label levels colname p_skew \"Skewness p-value\" p_kurt \"Kurtosis p-value\" p_chi2 \"Joint p-value\", modify",
      "collect style cell colname[p_skew p_kurt p_chi2], nformat(%7.3f)",
      "collect layout (rowname) (colname[p_skew p_kurt p_chi2])"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+test\\s+of\\s+proportions\\s+Male:\\s+Number\\s+of\\s+obs\\s+=\\s+4915")
  expect_manual_output_match(res, "Female:\\s+Number\\s+of\\s+obs\\s+=\\s+5434")
  expect_manual_output_match(res, "Male\\s+\\.0441506\\s+\\.0029302\\s+\\.0384074\\s+\\.0498937")
  expect_manual_output_match(res, "Female\\s+\\.0518955\\s+\\.0030091\\s+\\.0459978\\s+\\.0577932")
})

test_that("tablehypothesistests: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 4915L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

