# Stata 19 Data Management Reference Manual — import haverdirect
# https://www.stata.com/manuals/dimporthaverdirect.pdf
#
# Remarks and examples (Windows only; requires Haver Analytics cloud access):
#   import haverdirect FXRATES, describe
#   import haverdirect A228@FXRATES, describe detail
#   import haverdirect (A223 A228)@FXRATES, clear
#   describe
#   import haverdirect USARC23, describe saving(my_desc_file)
#   use my_desc_file, clear
#   describe
#   keep if frequency=="Quarterly" & strpos(description,"Goods")
#   import haverdirect, frommemory clear

test_that("dimporthaverdirect: manual examples describe and load FXRATES", {
  skip("Requires proprietary Haver Analytics database/API")
  res <- run_manual_example(c(
    "import haverdirect FXRATES, describe",
    "import haverdirect A228@FXRATES, describe detail",
    "import haverdirect (A223 A228)@FXRATES, clear",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Dataset:\\s+FXRATES")
  expect_manual_output_match(res, "A023\\s+Synthetic Euro calcul.*\\s+1980m1-2024m6\\s+Monthly\\s+FRB")
  expect_manual_output_match(res, "A112\\s+Foreign Exchange Rate.*\\s+1947m1-2024m6\\s+Monthly\\s+FRB")
  expect_manual_output_match(res, "A122\\s+Synthetic Euro calcul.*\\s+1980m1-2024m6\\s+Monthly\\s+FRB")
  expect_manual_output_match(res, "A124\\s+Synthetic Euro calcul.*\\s+1980m1-2024m6\\s+Monthly\\s+FRB")
  expect_manual_output_match(res, "A228\\s+Chile: Exchange Rate: Market or Par \\(Average, Peso/US\\$\\)")
  expect_manual_output_match(res, "Frequency:\\s+Monthly\\s+Time span:\\s+1957m4-2024m6")
  expect_manual_output_match(res, "Number of observations:\\s+807\\s+Date modified:\\s+28jun2024 15:01:00")
  expect_manual_output_match(res, "Number of series described:\\s+1")
  expect_manual_output_match(res, "Number of series requested:\\s+2")
  expect_manual_output_match(res, "Number of database\\(s\\) used:\\s+1 \\(FXRATES\\)")
  expect_manual_output_match(res, "All series have been successfully retrieved\\.")
  expect_manual_output_match(res, "Highest Haver frequency:\\s+Monthly")
  expect_manual_output_match(res, "Lowest Haver frequency:\\s+Monthly")
  expect_manual_output_match(res, "Frequency of Stata dataset:\\s+Monthly")
  expect_manual_output_match(res, "Observations:\\s+807")
  expect_manual_output_match(res, "Variables:\\s+3")
  expect_manual_output_match(res, "time\\s+double\\s+%tm")
  expect_manual_output_match(res, "a223_fxrates\\s+double\\s+%10\\.0g\\s+Foreign Exchange Rate: Brazil")
  expect_manual_output_match(res, "a228_fxrates\\s+double\\s+%10\\.0g\\s+Chile: Exchange Rate: Market or")
})

test_that("dimporthaverdirect: manual example loads selected series via frommemory", {
  skip("Requires proprietary Haver Analytics database/API")
  res <- run_manual_example(c(
    "import haverdirect USARC23, describe saving(my_desc_file)",
    "use my_desc_file, clear",
    "describe",
    "keep if frequency==\"Quarterly\" & strpos(description,\"Goods\")",
    "import haverdirect, frommemory clear"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+21,409")
  expect_manual_output_match(res, "Variables:\\s+8")
  expect_manual_output_match(res, "path\\s+str19\\s+%-19s\\s+Path to Haver file")
  expect_manual_output_match(res, "file\\s+str7\\s+%-9s\\s+Haver filename")
  expect_manual_output_match(res, "series\\s+str8\\s+%-9s\\s+Series name")
  expect_manual_output_match(res, "description\\s+str80\\s+%-80s\\s+Series description")
  expect_manual_output_match(res, "startdate\\s+str9\\s+%-9s\\s+Start date")
  expect_manual_output_match(res, "enddate\\s+str9\\s+%-9s\\s+End date")
  expect_manual_output_match(res, "frequency\\s+str9\\s+%-9s\\s+Frequency")
  expect_manual_output_match(res, "source\\s+str8\\s+%-9s\\s+Source")
  expect_manual_output_match(res, "\\(21,059 observations deleted\\)")
  expect_true(file.exists(file.path(res$workdir, "my_desc_file.dta")))
})
