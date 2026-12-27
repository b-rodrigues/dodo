# Stata 19 Data Management Reference Manual — import haver
# https://www.stata.com/manuals/dimporthaver.pdf
#
# Remarks and examples (Windows only; requires Haver Analytics databases):
#   import haver haverd, describe
#   import haver FXTWB@haverd, describe detail
#   import haver haverd, clear
#   import haver havermqa, describe saving(my_desc_file)
#   use my_desc_file, clear
#   describe
#   keep if frequency=="Monthly" & strpos(description,"Yield")
#   import haver, frommemory clear

test_that("dimporthaver: manual example describes Haver database contents", {
  skip("Requires proprietary Haver Analytics database/API")
  res <- run_manual_example(c(
    "import haver haverd, describe",
    "import haver FXTWB@haverd, describe detail"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Dataset:\\s+haverd")
  expect_manual_output_match(res, "Variable\\s+Description\\s+Time span\\s+Frequency\\s+Source")
  expect_manual_output_match(res, "FXTWB\\s+Nominal Broad Trade-W.*\\s+03jan2005-02mar2012\\s+Daily\\s+FRB")
  expect_manual_output_match(res, "FXTWM\\s+Nominal Trade-Weighte.*\\s+03jan2005-02mar2012\\s+Daily\\s+FRB")
  expect_manual_output_match(res, "FXTWOTP\\s+Nominal Trade-Weighte.*\\s+03jan2005-02mar2012\\s+Daily\\s+FRB")
  expect_manual_output_match(res, "Number of series described:\\s+3")
  expect_manual_output_match(res, "Series not found:\\s+0")
  expect_manual_output_match(res, "FXTWB\\s+Nominal Broad Trade-Weighted Exchange Value of the US\\$ \\(1/97=100\\)")
  expect_manual_output_match(res, "Frequency:\\s+Daily\\s+Time span:\\s+03jan2005-02mar2012")
  expect_manual_output_match(res, "Number of observations:\\s+1870\\s+Date modified:\\s+07mar2012 11:27:33")
  expect_manual_output_match(res, "Number of series described:\\s+1")
})

test_that("dimporthaver: manual example loads haverd and prints its summary", {
  skip("Requires proprietary Haver Analytics database/API")
  res <- run_manual_example(c(
    "import haver haverd, clear",
    "describe",
    "char list fxtwb_haverd[]"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of series requested:\\s+3")
  expect_manual_output_match(res, "Number of database\\(s\\) used:\\s+1 \\(HAVERD\\)")
  expect_manual_output_match(res, "All series have been successfully retrieved\\.")
  expect_manual_output_match(res, "Highest Haver frequency:\\s+Daily")
  expect_manual_output_match(res, "Lowest Haver frequency:\\s+Daily")
  expect_manual_output_match(res, "Frequency of Stata dataset:\\s+Daily")
  expect_manual_output_match(res, "Observations:\\s+1,870")
  expect_manual_output_match(res, "Variables:\\s+4")
  expect_manual_output_match(res, "time\\s+double\\s+%td")
  expect_manual_output_match(res, "fxtwb_haverd\\s+double\\s+%10\\.0g\\s+Nominal Broad Trade-Weighted")
  expect_manual_output_match(res, "fxtwb_haverd\\[HaverDB\\]:\\s+HAVERD")
  expect_manual_output_match(res, "fxtwb_haverd\\[Series\\]:\\s+FXTWB")
  expect_manual_output_match(res, "fxtwb_haverd\\[Frequency\\]:\\s+Daily")
})

test_that("dimporthaver: manual example loads selected series via frommemory", {
  skip("Requires proprietary Haver Analytics database/API")
  res <- run_manual_example(c(
    "import haver havermqa, describe saving(my_desc_file)",
    "use my_desc_file, clear",
    "describe",
    "keep if frequency==\"Monthly\" & strpos(description,\"Yield\")",
    "import haver, frommemory clear"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+161")
  expect_manual_output_match(res, "Variables:\\s+8")
  expect_manual_output_match(res, "path\\s+str1\\s+%-9s\\s+Path to Haver file")
  expect_manual_output_match(res, "file\\s+str8\\s+%-9s\\s+Haver filename")
  expect_manual_output_match(res, "series\\s+str7\\s+%-9s\\s+Series name")
  expect_manual_output_match(res, "description\\s+str80\\s+%-80s\\s+Series description")
  expect_manual_output_match(res, "startdate\\s+str7\\s+%-9s\\s+Start date")
  expect_manual_output_match(res, "enddate\\s+str7\\s+%-9s\\s+End date")
  expect_manual_output_match(res, "frequency\\s+str9\\s+%-9s\\s+Frequency")
  expect_manual_output_match(res, "source\\s+str3\\s+%-9s\\s+Source")
  expect_manual_output_match(res, "\\(152 observations deleted\\)")
  expect_true(file.exists(file.path(res$workdir, "my_desc_file.dta")))
})
