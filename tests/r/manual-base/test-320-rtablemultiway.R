# Stata 19 Base Reference Manual — tablemultiway
# https://www.stata.com/manuals/rtablemultiway.pdf
#
#   use "nhanes2l.dta"
#   label define yesno 0 "No" 1 "Yes"
#   label values highbp diabetes heartatk yesno
#   label variable diabetes "Diabetes"
#   table (agegrp) (sex highbp), nototals
#   table (agegrp) (sex highbp), nototals statistic(percent, across(highbp))
#   table (agegrp) (sex highbp), nototals statistic(percent, across(highbp#sex))
#   table (agegrp) (highbp sex), nototals statistic(percent, across(highbp))
#   collect layout (agegrp) (highbp[1]#sex)
#   table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes))
#   quietly: table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes)) name(table1)
#   quietly: table (sex agegrp) (highbp), nototals statistic(percent, across(highbp)) name(table1) append
#   quietly: table (sex agegrp) (heartatk), nototals statistic(percent, across(heartatk)) name(table1) append

test_that("tablemultiway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label values highbp diabetes heartatk yesno",
      "label variable diabetes \"Diabetes\"",
      "table (agegrp) (sex highbp), nototals",
      "table (agegrp) (sex highbp), nototals statistic(percent, across(highbp))",
      "table (agegrp) (sex highbp), nototals statistic(percent, across(highbp#sex))",
      "table (agegrp) (highbp sex), nototals statistic(percent, across(highbp))",
      "collect layout (agegrp) (highbp[1]#sex)",
      "table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes))",
      "quietly: table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes)) name(table1)",
      "quietly: table (sex agegrp) (highbp), nototals statistic(percent, across(highbp)) name(table1) append",
      "quietly: table (sex agegrp) (heartatk), nototals statistic(percent, across(heartatk)) name(table1) append"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Table\\s+1:\\s+7\\s+x\\s+2")
})

test_that("tablemultiway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

