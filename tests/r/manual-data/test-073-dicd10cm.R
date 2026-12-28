# Stata 19 Data Management Reference Manual — icd10cm
# https://www.stata.com/manuals/dicd10cm.pdf
#
# Example 1: Checking the validity of a variable
#   use hosp2015
#   icd10cm check diag1, version(2016) summary
#   generate use10 = (dmonth>=tm(2015m10))
#   icd10cm check diag1 if use10==1, version(2016)
# Example 2: Creating a variable with standardized codes
#   icd10cm clean diag1 if use10==1, pad generate(pdx)
#   tabulate pdx, sort
# Example 3: Creating a variable indicating diagnosis
#   icd10cm generate sepsis=diag1 if use10==1, range(A40* A41* A42*)
#   label define sepsis 0 "No sepsis" 1 "Sepsis"
#   label values sepsis sepsis
# Example 4: Finding diagnosis codes from descriptions
#   icd10cm search sepsis, version(2016)

test_that("dicd10cm: manual example 1 checks diagnosis codes before and after Oct 2015", {
  skip("Requires licensed ICD-10-CM medical code database")
  res <- run_manual_example(
    c(
      "use \"hosp2015.dta\"",
      "icd10cm check diag1, version(2016) summary",
      "generate use10 = (dmonth>=tm(2015m10))",
      "icd10cm check diag1 if use10==1, version(2016)"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Fictional WA hospital discharges\\)")
  expect_manual_output_match(res, "\\(diag1 contains no missing values\\)")
  expect_manual_output_match(res, "diag1 contains invalid codes:")
  expect_manual_output_match(res, "Invalid 1st char \\(not A-Z\\)\\s+1,916")
  expect_manual_output_match(res, "Code not defined\\s+32")
  expect_manual_output_match(res, "Total\\s+1,948")
  expect_manual_output_match(res, "Summary of invalid and undefined codes")
  expect_manual_output_match(res, "0389\\s+91\\s+Invalid 1st char")
  expect_manual_output_match(res, "65421\\s+57\\s+Invalid 1st char")
  expect_manual_output_match(res, "64511\\s+45\\s+Invalid 1st char")
  expect_manual_output_match(res, "71536\\s+33\\s+Invalid 1st char")
  expect_manual_output_match(res, "66411\\s+31\\s+Invalid 1st char")
  expect_manual_output_match(res, "\\(diag1 contains defined codes; no missing values\\)")
})

test_that("dicd10cm: manual example 2 cleans codes with pad and tabulates pdx", {
  skip("Requires licensed ICD-10-CM medical code database")
  res <- run_manual_example(
    c(
      "use \"hosp2015.dta\"",
      "generate use10 = (dmonth>=tm(2015m10))",
      "icd10cm clean diag1 if use10==1, pad generate(pdx)",
      "tabulate pdx, sort"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1,955 missing values generated\\)")
  expect_manual_output_match(res, "A41\\.9\\s+105\\s+5\\.30\\s+5\\.30")
  expect_manual_output_match(res, "O48\\.0\\s+40\\s+2\\.02\\s+7\\.32")
  expect_manual_output_match(res, "I21\\.4\\s+37\\s+1\\.87\\s+9\\.19")
  expect_manual_output_match(res, "O70\\.1\\s+36\\s+1\\.82\\s+11\\.01")
  expect_manual_output_match(res, "M17\\.11\\s+33\\s+1\\.67\\s+12\\.68")
  expect_manual_output_match(res, "O34\\.21\\s+28\\s+1\\.41\\s+14\\.09")
  expect_manual_output_match(res, "J96\\.01\\s+21\\s+1\\.06\\s+15\\.15")
  expect_manual_output_match(res, "M16\\.11\\s+21\\s+1\\.06\\s+16\\.21")
  expect_manual_output_match(res, "J18\\.9\\s+20\\s+1\\.01\\s+17\\.22")
  expect_manual_output_match(res, "O70\\.0\\s+20\\s+1\\.01\\s+18\\.23")
  expect_manual_output_match(res, "Total\\s+1,980\\s+100\\.00")
})

test_that("dicd10cm: manual example 3 generates and labels the sepsis indicator", {
  skip("Requires licensed ICD-10-CM medical code database")
  res <- run_manual_example(
    c(
      "use \"hosp2015.dta\"",
      "generate use10 = (dmonth>=tm(2015m10))",
      "icd10cm generate sepsis=diag1 if use10==1, range(A40* A41* A42*)",
      "label define sepsis 0 \"No sepsis\" 1 \"Sepsis\"",
      "label values sepsis sepsis",
      "label list sepsis",
      "tabulate sepsis if use10==1"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+No sepsis")
  expect_manual_output_match(res, "1\\s+Sepsis")
  expect_manual_output_match(res, "No sepsis\\s+1,837\\s+")
  expect_manual_output_match(res, "Sepsis\\s+143\\s+")
  expect_manual_output_match(res, "Total\\s+1,980")
})

test_that("dicd10cm: manual example 4 searches ICD-10-CM descriptions for sepsis", {
  skip("Requires licensed ICD-10-CM medical code database")
  res <- run_manual_example(
    c("icd10cm search sepsis, version(2016)"),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "A02\\.1\\s+Salmonella sepsis")
  expect_manual_output_match(res, "A22\\.7\\s+Anthrax sepsis")
  expect_manual_output_match(res, "A26\\.7\\s+Erysipelothrix sepsis")
  expect_manual_output_match(res, "A32\\.7\\s+Listerial sepsis")
})

test_that("dicd10cm: R oracle confirms hosp2015 structure and split at October 2015", {
  d <- manual_read_df("hosp2015")
  expect_equal(dim(d), c(3935L, 18L))
  use10 <- d$dmonth >= 669
  expect_equal(sum(use10), 1980L)
  expect_equal(sum(!use10), 1955L)
  expect_equal(sum(is.na(d$diag1) | d$diag1 == ""), 0L)
  top <- sort(table(d$diag1[use10]), decreasing = TRUE)
  expect_equal(as.integer(top[1:3]), c(105L, 40L, 37L))
  expect_equal(names(top)[1:3], c("A419", "O480", "I214"))
})
