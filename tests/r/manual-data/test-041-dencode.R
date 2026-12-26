# Stata 19 Data Management Reference Manual — dencode
# https://www.stata.com/manuals/dencode.pdf
#
#   use "hbp2.dta"
#   regress hbp sex race age_grp
#   encode sex, gen(gender)
#   regress hbp gender race age_grp

test_that("dencode: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hbp2.dta\"",
      "regress hbp sex race age_grp",
      "encode sex, gen(gender)",
      "regress hbp gender race age_grp"
    )
    , data = c("hbp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+2\\.01013476\\s+3\\s+\\.67004492\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+49\\.3886164\\s+1,117\\s+\\.044215413\\s+R-squared\\s+=\\s+0\\.0391")
  expect_manual_output_match(res, "gender\\s+\\.0394747\\s+\\.0130022\\s+3\\.04\\s+0\\.002\\s+\\.0139633\\s+\\.0649861")
  expect_manual_output_match(res, "race\\s+-\\.0409453\\s+\\.0113721\\s+-3\\.60\\s+0\\.000\\s+-\\.0632584\\s+-\\.0186322")
})

test_that("dencode: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hbp2")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1121L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

