# Stata 19 Data Management Reference Manual — icd
# https://www.stata.com/manuals/dicd.pdf
#
# Example 1: Summarizing information from multiple variables
#   use nhds2010
#   keep recid age sex dx1 dx2 dx3
#   list in 1/10, noobs
#   reshape long dx, i(recid) j(dxnum)
#   list in 1/9, sepby(recid) noobs
#   icd9 check dx, generate(prob)
#   generate anyprob=prob>0
#   by recid, sort: egen numprobs=total(anyprob)
#   list recid dxnum dx anyprob numprobs in 1/9, sepby(recid) noobs
#   drop prob anyprob
#   reshape wide dx, i(recid) j(dxnum)
#   list in 1/3, noobs
# Example 2: Adding multiple variables from ICD codes
#   use nhds2010, clear
#   forvalues i=1/3 {
#       icd9 check dx`i', generate(dx`i'_prob)
#   }

test_that("dicd: manual example 1 reshapes and summarizes ICD-9 codes", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\"",
      "keep recid age sex dx1 dx2 dx3",
      "list in 1/10, noobs",
      "reshape long dx, i(recid) j(dxnum)",
      "list in 1/9, sepby(recid) noobs",
      "icd9 check dx, generate(prob)",
      "generate anyprob=prob>0",
      "by recid, sort: egen numprobs=total(anyprob)",
      "list recid dxnum dx anyprob numprobs in 1/9, sepby(recid) noobs",
      "drop prob anyprob",
      "reshape wide dx, i(recid) j(dxnum)",
      "list in 1/3, noobs"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Adult same-day discharges, 2010\\)")
  expect_manual_output_match(res, "85\\s+Female\\s+4414\\s+99811\\s+14275\\s+84")
  expect_manual_output_match(res, "23\\s+Male\\s+25013\\s+3572\\s+-2506\\s+105")
  expect_manual_output_match(res, "j = 1 2 3")
  expect_manual_output_match(res, "Number of observations\\s+2,210\\s+->\\s+6,630")
  expect_manual_output_match(res, "Number of variables\\s+6\\s+->\\s+5")
  expect_manual_output_match(res, "dxnum")
  expect_manual_output_match(res, "84\\s+1\\s+4414\\s+85\\s+Female")
  expect_manual_output_match(res, "84\\s+3\\s+14275\\s+85\\s+Female")
  expect_manual_output_match(res, "105\\s+3\\s+-2506\\s+23\\s+Male")
  expect_manual_output_match(res, "\\(dx contains 358 missing values\\)")
  expect_manual_output_match(res, "Code too short\\s+177")
  expect_manual_output_match(res, "Invalid 1st char \\(not 0-9, E, or V\\)\\s+875")
  expect_manual_output_match(res, "Invalid 2nd char \\(not 0-9\\)\\s+128")
  expect_manual_output_match(res, "Invalid 5th char \\(not 0-9\\)\\s+36")
  expect_manual_output_match(res, "Code not defined\\s+778")
  expect_manual_output_match(res, "Total\\s+1,994")
  expect_manual_output_match(res, "84\\s+3\\s+14275\\s+1\\s+1")
  expect_manual_output_match(res, "105\\s+3\\s+-2506\\s+1\\s+1")
  expect_manual_output_match(res, "Number of observations\\s+6,630\\s+->\\s+2,210")
  expect_manual_output_match(res, "Number of variables\\s+6\\s+->\\s+7")
  expect_manual_output_match(res, "84\\s+4414\\s+99811\\s+14275\\s+85\\s+Female\\s+1")
  expect_manual_output_match(res, "105\\s+25013\\s+3572\\s+-2506\\s+23\\s+Male\\s+1")
})

test_that("dicd: manual example 2 loops icd9 check over dx1-dx3", {
  skip("Requires licensed ICD-9 medical code database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\", clear",
      "forvalues i=1/3 {",
      "    icd9 check dx`i', generate(dx`i'_prob)",
      "}"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(dx1 contains defined ICD-9-CM codes; no missing values\\)")
  expect_manual_output_match(res, "\\(dx2 contains defined ICD-9-CM codes; 179 missing values\\)")
  expect_manual_output_match(res, "\\(dx3 contains 179 missing values\\)")
  expect_manual_output_match(res, "Total\\s+1,994")
})

test_that("dicd: R oracle confirms the nhds2010 extract structure", {
  d <- manual_read_df("nhds2010")
  expect_equal(nrow(d), 2210L)
  expect_equal(ncol(d), 15L)
  expect_true(all(c("recid", "age", "sex", "dx1", "dx2", "dx3", "dx3corr") %in%
                    names(d)))
  expect_equal(d$recid[1:5], c(84, 105, 255, 651, 696))
  expect_equal(as.character(d$dx1[1:5]), c("4414", "25013", "51909", "9678", "V271"))
  expect_equal(sum(grepl("-", as.character(d$dx3))), 1009L)
})
