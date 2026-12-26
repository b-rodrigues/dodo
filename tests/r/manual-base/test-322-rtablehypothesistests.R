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
  expect_manual_output_match(res, "diff\\s+-\\.0077449\\s+\\.0042001")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0663")
  expect_manual_output_match(res, "prtest diabetes, by\\(sex\\)\\s+0\\.044\\s+0\\.052\\s+-0\\.008\\s+0\\.066")
  expect_manual_output_match(res, "prtest heartatk, by\\(sex\\)\\s+0\\.065\\s+0\\.029\\s+0\\.036\\s+0\\.000")
  expect_manual_output_match(res, "prtest highbp, by\\(sex\\)\\s+0\\.469\\s+0\\.381\\s+0\\.088\\s+0\\.000")
  expect_manual_output_match(res, "Diabetes\\s+0\\.044\\s+0\\.052\\s+-0\\.008\\s+0\\.066")
  expect_manual_output_match(res, "Heart attack\\s+0\\.065\\s+0\\.029\\s+0\\.036\\s+0\\.000")
  expect_manual_output_match(res, "High BP\\s+0\\.469\\s+0\\.381\\s+0\\.088\\s+0\\.000")
  expect_manual_output_match(res, "height\\s+10,351\\s+0\\.0000\\s+0\\.0000\\s+147\\.47\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+10,351\\s+0\\.0000\\s+0\\.0000\\s+801\\.40\\s+0\\.0000")
  expect_manual_output_match(res, "bpdiast\\s+10,351\\s+0\\.0000\\s+0\\.0000\\s+362\\.54\\s+0\\.0000")
  expect_manual_output_match(res, "Table\\s+1:\\s+3\\s+x\\s+3")
  expect_manual_output_match(res, "Height \\(cm\\)\\s+0\\.000\\s+0\\.000\\s+0\\.000")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.000\\s+0\\.000\\s+0\\.000")
  expect_manual_output_match(res, "Diastolic blood pressure\\s+0\\.000\\s+0\\.000\\s+0\\.000")
})

