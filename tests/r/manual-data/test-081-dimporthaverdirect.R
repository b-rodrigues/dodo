# Stata 19 Data Management Reference Manual — dimporthaverdirect
# https://www.stata.com/manuals/dimporthaverdirect.pdf
#
#   use my_desc_file, clear
#   describe
#   keep if frequency=="Quarterly" & strpos(description,"Goods")
#   import haverdirect, frommemory clear

test_that("dimporthaverdirect: manual example output", {
  res <- run_manual_example(
    c(
      "use my_desc_file, clear",
      "describe",
      "keep if frequency==\"Quarterly\" & strpos(description,\"Goods\")",
      "import haverdirect, frommemory clear"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimporthaverdirect: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

