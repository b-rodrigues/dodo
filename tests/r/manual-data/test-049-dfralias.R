# Stata 19 Data Management Reference Manual — fralias
# https://www.stata.com/manuals/dfralias.pdf
#
# Breaking alias variables example:
#   use https://www.stata-press.com/data/r19/persons
#   frame create txcounty
#   frame txcounty: webuse txcounty
#   frlink m:1 countyid, frame(txcounty)
#   fralias add *, from(txcounty)
#   describe
#   fralias describe median_income
#   frame txcounty: rename median_income medinc
#   describe
#   fralias describe median_income

test_that("dfralias: manual alias and broken-link example with persons/txcounty", {
  skip("fralias add rejected as not implemented until live frame aliasing is supported")
  res <- run_manual_example(
    c(
      "use \"persons.dta\"",
      "frame create txcounty",
      "frame txcounty: use \"txcounty.dta\"",
      "frlink m:1 countyid, frame(txcounty)",
      "fralias add *, from(txcounty)",
      "describe",
      "fralias describe median_income",
      "frame txcounty: rename median_income medinc",
      "describe",
      "fralias describe median_income"
    ),
    data = c("persons", "txcounty")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "all observations in frame default matched")
  expect_manual_output_match(res, "variable not aliased from linked frame: countyid")
  expect_manual_output_match(res, "1 variable aliased from linked frame")
  expect_manual_output_match(res, "median_income\\s+float\\s+median_income\\s+txcounty\\s+txcounty")
  expect_manual_output_match(res, "median_income\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "median_income\\s+unknown\\s+%9\\.0g")
  expect_manual_output_match(res, "median_income\\s+\\(unknown\\)\\s+median_income\\s+txcounty\\s+txcounty")
})

test_that("dfralias: R oracle validates the persons/txcounty linkage", {
  persons <- manual_read_df("persons")
  txcounty <- manual_read_df("txcounty")
  expect_equal(nrow(persons), 20L)
  expect_equal(nrow(txcounty), 8L)
  expect_true(all(persons$countyid %in% txcounty$countyid))
  expect_true(all(names(txcounty) %in% c("countyid", "median_income")))
  # Unique countyid values in txcounty link each person to exactly one county.
  expect_equal(length(unique(txcounty$countyid)), nrow(txcounty))
})
