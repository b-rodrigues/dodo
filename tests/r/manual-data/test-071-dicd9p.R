# Stata 19 Data Management Reference Manual — icd9p
# https://www.stata.com/manuals/dicd9p.pdf
#
# Example 1:
#   use nhds2010
#   icd9p clean pr1, dots pad
#   list recid pr1 in 1/5
# Example 2:
#   icd9p lookup 38.34
# Example 3:
#   icd9p check pr1
#   icd9p generate pr1descr = pr1, description long
#   tabulate pr1descr [fweight=wgt] if chf==1, missing sort
# (chf is created as in [D] icd9 example 4:
#   icd9 generate chf = dx1, range(398.91 428*))

test_that("dicd9p: manual example 1 cleans procedure codes and lists first five", {
  skip("Requires licensed ICD-9-CM procedure database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\"",
      "icd9p clean pr1, dots pad",
      "list recid pr1 in 1/5"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(821 changes made\\)")
  expect_manual_output_match(res, "1\\.\\s+84\\s+38\\.34")
  expect_manual_output_match(res, "2\\.\\s+105\\s*$")
  expect_manual_output_match(res, "3\\.\\s+255\\s*$")
  expect_manual_output_match(res, "4\\.\\s+651\\s*$")
  expect_manual_output_match(res, "5\\.\\s+696\\s+73\\.59")
})

test_that("dicd9p: manual example 2 looks up procedure code 38.34", {
  skip("Requires licensed ICD-9-CM procedure database")
  res <- run_manual_example(
    c(
      "icd9p lookup 38.34",
      "icd9p lookup 38.3*"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1 match found:")
  expect_manual_output_match(res, "38\\.34\\s+aorta resection & anast")
})

test_that("dicd9p: manual example 3 checks and labels procedures among CHF discharges", {
  skip("Requires licensed ICD-9-CM procedure database")
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\"",
      "icd9 generate chf = dx1, range(398.91 428*)",
      "icd9p check pr1",
      "icd9p generate pr1descr = pr1, description long",
      "tabulate pr1descr [fweight=wgt] if chf==1, missing sort"
    ),
    data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(pr1 contains defined ICD-9-CM procedure codes; 1389 missing values\\)")
  expect_manual_output_match(res, "7,185\\s+58\\.93\\s+58\\.93")
  expect_manual_output_match(res, "37\\.22 left heart cardiac cath\\s+1,906\\s+15\\.63\\s+74\\.57")
  expect_manual_output_match(res, "92\\.05 c-vasc scan/isotop funct\\s+1,027\\s+8\\.42\\s+82\\.99")
  expect_manual_output_match(res, "88\\.72 dx ultrasound-heart\\s+776\\s+6\\.36\\s+89\\.35")
  expect_manual_output_match(res, "03\\.31 spinal tap\\s+498\\s+4\\.08\\s+93\\.44")
  expect_manual_output_match(res, "39\\.95 hemodialysis\\s+388\\s+3\\.18\\s+96\\.62")
  expect_manual_output_match(res, "34\\.91 thoracentesis\\s+138\\s+1\\.13\\s+97\\.75")
  expect_manual_output_match(res, "99\\.60 cardiopulm resuscita nos\\s+112\\s+0\\.92\\s+98\\.67")
  expect_manual_output_match(res, "37\\.94 implt/repl carddefib tot\\s+110\\s+0\\.90\\s+99\\.57")
  expect_manual_output_match(res, "89\\.44 cardiac stress test nec\\s+52\\s+0\\.43\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+12,192\\s+100\\.00")
})

test_that("dicd9p: R oracle confirms pr1 code counts and CHF weights", {
  d <- manual_read_df("nhds2010")
  expect_equal(sum(d$pr1 != ""), 821L)
  expect_equal(sum(d$pr1 == ""), 1389L)
  expect_equal(as.character(d$pr1[1:5]), c("3834", "", "", "", "7359"))
  chf <- grepl("^(39891|428)", as.character(d$dx1))
  expect_equal(sum(d$wgt[chf]), 12192)
})
