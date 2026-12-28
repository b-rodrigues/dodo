# Stata 19 Data Management Reference Manual — icd9
# https://www.stata.com/manuals/dicd9.pdf
#
# Example 1: Checking the validity of a variable
#   use nhds2010
#   replace dx3=subinstr(dx3,"-"," ",.)
#   list recid dx1 dx2 dx3 pr1 in 1/5
#   icd9 check dx1, generate(prob1)
#   icd9 check dx2, generate(prob2)
#   icd9 check dx3, generate(prob3)
#   icd9 check dx3corr
# Example 2: icd9 clean dx1, dots pad
# Example 3: icd9 search "heart failure" chf, or
#            icd9 lookup 428*
#            icd9 lookup 428/4289
# Example 4: icd9 generate chf = dx1, range(398.91 428*)
#            tabulate chf [fweight=wgt]

test_that("dicd9: manual example 1 checks diagnosis variables", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\"",
      "replace dx3=subinstr(dx3,\"-\",\" \",.)",
      "list recid dx1 dx2 dx3 pr1 in 1/5",
      "icd9 check dx1, generate(prob1)",
      "icd9 check dx2, generate(prob2)",
      "icd9 check dx3, generate(prob3)",
      "icd9 check dx3corr"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1,009 real changes made\\)")
  expect_manual_output_match(res, "1\\.\\s+84\\s+4414\\s+99811\\s+14275\\s+3834")
  expect_manual_output_match(res, "2\\.\\s+105\\s+25013\\s+3572\\s+2506")
  expect_manual_output_match(res, "3\\.\\s+255\\s+51909\\s+1489\\s+V146")
  expect_manual_output_match(res, "4\\.\\s+651\\s+9678\\s+E8528\\s+8")
  expect_manual_output_match(res, "5\\.\\s+696\\s+V271\\s+64421\\s+16564\\s+7359")
  expect_manual_output_match(res, "\\(dx1 contains defined ICD-9-CM codes; no missing values\\)")
  expect_manual_output_match(res, "\\(dx2 contains defined ICD-9-CM codes; 179 missing values\\)")
  expect_manual_output_match(res, "\\(dx3 contains 277 missing values\\)")
  expect_manual_output_match(res, "Code too short\\s+79")
  expect_manual_output_match(res, "Invalid 2nd char \\(not 0-9\\)\\s+128")
  expect_manual_output_match(res, "Code not defined\\s+793")
  expect_manual_output_match(res, "Total\\s+1,000")
  expect_manual_output_match(res, "\\(dx3corr contains defined ICD-9-CM codes; 356 missing values\\)")
})

test_that("dicd9: manual example 2 cleans dx1 with dots and pad", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\", clear",
      "icd9 clean dx1, dots pad"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(2210 changes made\\)")
})

test_that("dicd9: manual example 3 searches and looks up heart-failure codes", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\", clear",
      "icd9 search \"heart failure\" chf, or",
      "icd9 lookup 428*",
      "icd9 lookup 428/4289"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "5 matches found:")
  expect_manual_output_match(res, "398\\.91\\s+rheumatic heart failure")
  expect_manual_output_match(res, "428\\s+heart failure\\*")
  expect_manual_output_match(res, "428\\.0\\s+chf nos")
  expect_manual_output_match(res, "428\\.1\\s+left heart failure")
  expect_manual_output_match(res, "428\\.9\\s+heart failure nos")
  expect_manual_output_match(res, "19 matches found:")
  expect_manual_output_match(res, "428\\.43\\s+ac/chr syst/dia hrt fail")
})

test_that("dicd9: manual example 4 generates the weighted CHF indicator", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\", clear",
      "icd9 generate chf = dx1, range(398.91 428*)",
      "tabulate chf [fweight=wgt]"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+563,048\\s+97\\.88\\s+97\\.88")
  expect_manual_output_match(res, "1\\s+12,192\\s+2\\.12\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+575,240\\s+100\\.00")
})

test_that("dicd9: R oracle confirms the nhds2010 replacements and CHF weights", {
  d <- manual_read_df("nhds2010")
  expect_equal(sum(grepl("-", as.character(d$dx3))), 1009L)
  expect_equal(sum(d$dx2 == ""), 179L)
  expect_equal(sum(d$wgt), 575240)
  chf <- grepl("^(39891|428)", as.character(d$dx1))
  expect_equal(sum(chf), 39L)
  expect_equal(sum(d$wgt[chf]), 12192)
})
