# Stata 19 Data Management Reference Manual — clonevar
# https://www.stata.com/manuals/dclonevar.pdf
#
# Example 1:
#   use "travel.dta"
#   describe mode
#   label list travel
#   clonevar airtrain = mode if mode == 1 | mode == 2
#   describe mode airtrain
#   list mode airtrain in 1/5

test_that("dclonevar: manual example 1 clones mode with its label and format", {
  res <- run_manual_example(
    c(
      "use \"travel.dta\"",
      "describe mode",
      "label list travel",
      "clonevar airtrain = mode if mode == 1 | mode == 2",
      "describe mode airtrain",
      "list mode airtrain in 1/5"
    ),
    data = c("travel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mode\\s+byte\\s+%8\\.0g\\s+travel\\s+Travel mode alternatives")
  expect_manual_output_match(res, "1\\s+Air")
  expect_manual_output_match(res, "2\\s+Train")
  expect_manual_output_match(res, "3\\s+Bus")
  expect_manual_output_match(res, "4\\s+Car")
  expect_manual_output_match(res, "\\(420 missing values generated\\)")
  expect_manual_output_match(res, "airtrain\\s+byte\\s+%8\\.0g\\s+travel\\s+Travel mode alternatives")
  expect_manual_output_match(res, "1\\.\\s+Air\\s+Air")
  expect_manual_output_match(res, "2\\.\\s+Train\\s+Train")
  expect_manual_output_match(res, "3\\.\\s+Bus\\s+\\.")
  expect_manual_output_match(res, "4\\.\\s+Car\\s+\\.")
  expect_manual_output_match(res, "5\\.\\s+Air\\s+Air")
})

test_that("dclonevar: R oracle checks travel.dta labels and airtrain condition", {
  raw <- haven::read_dta(manual_data_path("travel"))
  expect_equal(attr(raw$mode, "labels"), c(Air = 1, Train = 2, Bus = 3, Car = 4))
  d <- manual_read_df("travel")
  expect_equal(nrow(d), 840L)
  expect_equal(as.integer(table(d$mode)), rep(210L, 4))
  expect_equal(sum(d$mode == 1 | d$mode == 2), 420L)
  expect_equal(sum(!(d$mode == 1 | d$mode == 2)), 420L)
})
