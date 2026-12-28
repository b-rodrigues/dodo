# Stata 19 Data Management Reference Manual — encode
# https://www.stata.com/manuals/dencode.pdf
#
# Example 1:
#   use "hbp2.dta"
#   regress hbp sex race age_grp
#   encode sex, gen(gender)
#   regress hbp gender race age_grp
# Example 2:
#   list sex gender in 1/4
#   list sex gender in 1/4, nolabel
#   label list gender

test_that("dencode: manual example 1 encodes the string sex variable", {
  res <- run_manual_example(
    c(
      "use \"hbp2.dta\"",
      "capture noisily regress hbp sex race age_grp",
      "encode sex, gen(gender)",
      "regress hbp gender race age_grp"
    ),
    data = c("hbp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "no observations")
  expect_manual_output_match(res, "Model\\s+2\\.01013476\\s+3\\s+\\.67004492\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+49\\.3886164\\s+1,117\\s+\\.044215413\\s+R-squared\\s+=\\s+0\\.0391")
  expect_manual_output_match(res, "gender\\s+\\.0394747\\s+\\.0130022\\s+3\\.04\\s+0\\.002\\s+\\.0139633\\s+\\.0649861")
  expect_manual_output_match(res, "race\\s+-\\.0409453\\s+\\.0113721\\s+-3\\.60\\s+0\\.000\\s+-\\.0632584\\s+-\\.0186322")
})

test_that("dencode: manual example 2 prints encoded values and value label", {
  res <- run_manual_example(
    c(
      "use \"hbp2.dta\", clear",
      "encode sex, gen(gender)",
      "list sex gender in 1/4",
      "list sex gender in 1/4, nolabel",
      "label list gender"
    ),
    data = c("hbp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+female\\s+female")
  expect_manual_output_match(res, "2\\.\\s+\\.")
  expect_manual_output_match(res, "3\\.\\s+male\\s+male")
  expect_manual_output_match(res, "1\\.\\s+female\\s+1")
  expect_manual_output_match(res, "3\\.\\s+male\\s+2")
  expect_manual_output_match(res, "1\\s+female")
  expect_manual_output_match(res, "2\\s+male")
})

test_that("dencode: R oracle validates hbp2 sex and hbp data", {
  d <- manual_read_df("hbp2")
  expect_equal(nrow(d), 1130L)
  expect_equal(ncol(d), 7L)
  expect_equal(names(d), c("id", "city", "year", "age_grp", "race", "hbp", "sex"))
  expect_equal(sum(d$sex == "female"), 433L)
  expect_equal(sum(d$sex == "male"), 695L)
  expect_equal(sum(d$sex == ""), 2L)
  expect_equal(sum(d$hbp == 1), 55L)
  expect_equal(sum(d$hbp == 0), 1075L)
})
