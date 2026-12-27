# Stata 19 Data Management Reference Manual — import spss
# https://www.stata.com/manuals/dimportspss.pdf
#
# Example 1: Importing an SPSS file into Stata
#   copy https://www.stata.com/sampledata/auto.sav auto.sav
#   import spss auto                  // (12 vars, 74 obs)
#   describe
#   import spss make weight using auto, clear // (2 vars, 74 obs)
#   describe
# Example 2: Export all Stata data to an SPSS file
#   use food_consumption, clear
#   export spss food_consumption      // file food_consumption.sav saved

test_that("dimportspss: manual example 1 imports all and a subset of auto.sav", {
  skip("Binary SPSS SAV format not yet implemented")
  sav <- manual_cached_url("https://www.stata.com/sampledata/auto.sav", "auto.sav")
  res <- run_manual_example(
    c(
      "import spss auto",
      "describe",
      "import spss make weight using auto, clear",
      "describe"
    ),
    local_files = list("auto.sav" = sav)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(12 vars, 74 obs\\)")
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_manual_output_match(res, "make\\s+str17\\s+%17s")
  expect_manual_output_match(res, "price\\s+int\\s+%5\\.0f")
  expect_manual_output_match(res, "mpg\\s+byte\\s+%2\\.0f")
  expect_manual_output_match(res, "rep78\\s+byte\\s+%1\\.0f")
  expect_manual_output_match(res, "headroom\\s+double\\s+%3\\.1f")
  expect_manual_output_match(res, "trunk\\s+byte\\s+%2\\.0f")
  expect_manual_output_match(res, "weight\\s+int\\s+%4\\.0f")
  expect_manual_output_match(res, "length\\s+int\\s+%3\\.0f")
  expect_manual_output_match(res, "turn\\s+byte\\s+%2\\.0f")
  expect_manual_output_match(res, "displacement\\s+int\\s+%3\\.0f")
  expect_manual_output_match(res, "gear_ratio\\s+double\\s+%4\\.2f")
  expect_manual_output_match(res, "foreign\\s+byte\\s+%1\\.0f")
  expect_manual_output_match(res, "\\(2 vars, 74 obs\\)")
  expect_manual_output_match(res, "Variables:\\s+2")
  expect_manual_output_match(res, "make\\s+str17\\s+%17s")
  expect_manual_output_match(res, "weight\\s+int\\s+%4\\.0f")
})

test_that("dimportspss: manual example 2 exports food consumption to SPSS", {
  skip("Binary SPSS SAV format not yet implemented")
  res <- run_manual_example(
    c(
      "use \"food_consumption.dta\", clear",
      "export spss food_consumption"
    ),
    data = c("food_consumption")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Food consumption\\)")
  expect_manual_output_match(res, "file food_consumption\\.sav saved")
  expect_true(file.exists(file.path(res$workdir, "food_consumption.sav")))
})

test_that("dimportspss: R oracle confirms auto and food consumption metadata", {
  auto <- manual_read_df("auto")
  expect_equal(dim(auto), c(74L, 12L))
  expect_equal(auto$make[1], "AMC Concord")
  food <- haven::read_dta(manual_data_path("food_consumption"))
  expect_equal(attr(food, "label"), "Food consumption")
  expect_gt(nrow(food), 0L)
})
