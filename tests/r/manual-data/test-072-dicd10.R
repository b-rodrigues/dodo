# Stata 19 Data Management Reference Manual — icd10
# https://www.stata.com/manuals/dicd10.pdf
#
# Example 1:
#   use australia10
#   list in 1/10, sepby(cause) noobs
#   icd10 check cause, generate(prob)
#   drop prob
#   icd10 check cause, generate(prob) year(2010)
# Example 2:
#   icd10 clean cause, replace
#   gsort -deaths
#   list cause sex deaths in 1/10, sepby(cause)
# Example 3: icd10 lookup I21.9
# Example 4:
#   icd10 generate shark=cause, range(W56)
#   tabulate shark [fweight=deaths]
#   icd10 generate mi=cause, range(I210/I219 I220/I229 I230/I238)
#   tabulate mi [fweight=deaths]

test_that("dicd10: manual example 1 checks ICD-10 codes for 2010", {
  skip("Requires licensed ICD-10 medical code database")
  res <- run_manual_example(
    c(
      "use \"australia10.dta\"",
      "list in 1/10, sepby(cause) noobs",
      "icd10 check cause, generate(prob)",
      "drop prob",
      "icd10 check cause, generate(prob) year(2010)"
    ),
    data = c("australia10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Australian mortality data, 2010\\)")
  expect_manual_output_match(res, "A020\\s+Male\\s+1")
  expect_manual_output_match(res, "A020\\s+Female\\s+4")
  expect_manual_output_match(res, "A021\\s+Male\\s+3")
  expect_manual_output_match(res, "A021\\s+Female\\s+1")
  expect_manual_output_match(res, "A047\\s+Male\\s+16")
  expect_manual_output_match(res, "A047\\s+Female\\s+25")
  expect_manual_output_match(res, "A048\\s+Female\\s+4")
  expect_manual_output_match(res, "A049\\s+Male\\s+1")
  expect_manual_output_match(res, "A063\\s+Male\\s+1")
  expect_manual_output_match(res, "\\(cause contains no missing values\\)")
  expect_manual_output_match(res, "cause contains undefined codes:")
  expect_manual_output_match(res, "77\\.\\s+Valid only for previous versions\\s+9")
  expect_manual_output_match(res, "Total\\s+9")
  expect_manual_output_match(res, "\\(cause contains defined codes; no missing values\\)")
})

test_that("dicd10: manual example 2 cleans causes and lists top death causes", {
  skip("Requires licensed ICD-10 medical code database")
  res <- run_manual_example(
    c(
      "use \"australia10.dta\", clear",
      "icd10 clean cause, replace",
      "gsort -deaths",
      "list cause sex deaths in 1/10, sepby(cause)"
    ),
    data = c("australia10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "variable cause was str4 now str5")
  expect_manual_output_match(res, "\\(2,921 real changes made\\)")
  expect_manual_output_match(res, "1\\.\\s+I21\\.9\\s+Male\\s+5,?057")
  expect_manual_output_match(res, "2\\.\\s+I21\\.9\\s+Female\\s+4,?885")
  expect_manual_output_match(res, "3\\.\\s+C34\\.9\\s+Male\\s+4,?859")
  expect_manual_output_match(res, "4\\.\\s+I25\\.9\\s+Male\\s+3,?805")
  expect_manual_output_match(res, "5\\.\\s+I25\\.9\\s+Female\\s+3,?636")
  expect_manual_output_match(res, "6\\.\\s+F03\\s+Female\\s+3,?517")
  expect_manual_output_match(res, "7\\.\\s+C61\\s+Male\\s+3,?236")
  expect_manual_output_match(res, "8\\.\\s+I64\\s+Female\\s+3,?204")
  expect_manual_output_match(res, "9\\.\\s+C34\\.9\\s+Female\\s+3,?130")
  expect_manual_output_match(res, "10\\.\\s+C50\\.9\\s+Female\\s+2,?842")
})

test_that("dicd10: manual example 3 looks up code I21.9", {
  skip("Requires licensed ICD-10 medical code database")
  res <- run_manual_example(
    c("icd10 lookup I21.9"),
    data = c("australia10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "I21\\.9\\s+Acute myocardial infarction, unspecified")
})

test_that("dicd10: manual example 4 generates weighted shark and MI indicators", {
  skip("Requires licensed ICD-10 medical code database")
  res <- run_manual_example(
    c(
      "use \"australia10.dta\", clear",
      "icd10 generate shark=cause, range(W56)",
      "tabulate shark [fweight=deaths]",
      "icd10 generate mi=cause, range(I210/I219 I220/I229 I230/I238)",
      "tabulate mi [fweight=deaths]"
    ),
    data = c("australia10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+143,472\\s+100\\.00\\s+100\\.00")
  expect_manual_output_match(res, "1\\s+1\\s+0\\.00\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+143,473\\s+100\\.00")
  expect_manual_output_match(res, "0\\s+133,522\\s+93\\.06\\s+93\\.06")
  expect_manual_output_match(res, "1\\s+9,951\\s+6\\.94\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+143,473\\s+100\\.00")
})

test_that("dicd10: R oracle confirms mortality totals and indicator weights", {
  d <- manual_read_df("australia10")
  expect_equal(dim(d), c(3322L, 3L))
  expect_equal(sum(d$deaths), 143473)
  cause <- as.character(d$cause)
  expect_equal(sum(d$deaths[cause == "W56"]), 1)
  mi <- grepl("^I2(1[0-9]|2[0-9]|3[0-8])", cause)
  expect_equal(sum(d$deaths[mi]), 9951)
  expect_equal(as.character(d$cause[1:10]),
               c("A020", "A020", "A021", "A021", "A047", "A047",
                 "A048", "A049", "A049", "A063"))
})
