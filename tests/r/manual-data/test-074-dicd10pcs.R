# Stata 19 Data Management Reference Manual — icd10pcs
# https://www.stata.com/manuals/dicd10pcs.pdf
#
# Example 1:
#   use hosp2015
#   drop if dmonth < tm(2015m10)
#   icd10pcs check proc1, version(2016)
# Example 2:
#   icd10pcs clean proc1, replace
# Example 3:
#   icd10pcs generate top3 = proc1, range(10E0XZZ 10D00Z1 0SRC0J9)
#   tabulate proc1 if top3==1, summarize(billed) freq means
# Example 4:
#   icd10pcs lookup 10E0XZZ 10D00Z1 0SRC0J9, version(2016)

pcs_setup <- c(
  "use \"hosp2015.dta\"",
  "drop if dmonth < tm(2015m10)"
)

test_that("dicd10pcs: manual example 1 drops pre-October records and checks proc1", {
  skip("Requires licensed ICD-10-PCS procedure database")
  res <- run_manual_example(
    c(
      pcs_setup,
      "icd10pcs check proc1, version(2016)"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Fictional WA hospital discharges\\)")
  expect_manual_output_match(res, "\\(1,955 observations deleted\\)")
  expect_manual_output_match(res, "\\(proc1 contains defined codes; 594 missing values\\)")
})

test_that("dicd10pcs: manual example 2 cleans proc1 in place", {
  skip("Requires licensed ICD-10-PCS procedure database")
  res <- run_manual_example(
    c(
      pcs_setup,
      "icd10pcs clean proc1, replace"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "variable proc1 was str7 now str8")
  expect_manual_output_match(res, "\\(1,980 real changes made\\)")
})

test_that("dicd10pcs: manual example 3 summarizes billed amounts for top3 procedures", {
  skip("Requires licensed ICD-10-PCS procedure database")
  res <- run_manual_example(
    c(
      pcs_setup,
      "icd10pcs clean proc1, replace",
      "icd10pcs generate top3 = proc1, range(10E0XZZ 10D00Z1 0SRC0J9)",
      "tabulate proc1 if top3==1, summarize(billed) freq means"
    ),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Summary of Amount")
  expect_manual_output_match(res, "Procedure 1\\s+Mean\\s+Freq\\.")
  expect_manual_output_match(res, "0SR\\.C0J9\\s+60\\.62\\s+40")
  expect_manual_output_match(res, "10D\\.00Z1\\s+27\\.55\\s+92")
  expect_manual_output_match(res, "10E\\.0XZZ\\s+14\\.05\\s+180")
  expect_manual_output_match(res, "Total\\s+24\\.00\\s+312")
})

test_that("dicd10pcs: manual example 4 looks up top procedure descriptions", {
  skip("Requires licensed ICD-10-PCS procedure database")
  res <- run_manual_example(
    c("icd10pcs lookup 10E0XZZ 10D00Z1 0SRC0J9, version(2016)"),
    data = c("hosp2015")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0SR\\.C0J9\\s+Replace of R Knee Jt with Synth Sub, Cement, Open Approach")
  expect_manual_output_match(res, "10D\\.00Z1\\s+Extraction of POC, Low Cervical, Open Approach")
  expect_manual_output_match(res, "10E\\.0XZZ\\s+Delivery of Products of Conception, External Approach")
})

test_that("dicd10pcs: R oracle confirms the procedure counts and billed means", {
  d <- manual_read_df("hosp2015")
  expect_equal(dim(d), c(3935L, 18L))
  use10 <- d$dmonth >= 669
  expect_equal(sum(!use10), 1955L)
  proc <- as.character(d$proc1[use10])
  expect_equal(sum(proc == "" | is.na(proc)), 594L)
  top3 <- proc %in% c("10E0XZZ", "10D00Z1", "0SRC0J9")
  expect_equal(sum(top3), 312L)
  expect_equal(sum(proc == "0SRC0J9"), 40L)
  expect_equal(sum(proc == "10D00Z1"), 92L)
  expect_equal(sum(proc == "10E0XZZ"), 180L)
  expect_equal(mean(d$billed[use10][proc == "0SRC0J9"]), 60.621,
               tolerance = 1e-3)
  expect_equal(mean(d$billed[use10][proc == "10D00Z1"]), 27.546,
               tolerance = 1e-3)
  expect_equal(mean(d$billed[use10][proc == "10E0XZZ"]), 14.048,
               tolerance = 1e-3)
})
