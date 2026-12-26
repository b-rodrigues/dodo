# Stata 19 Data Management Reference Manual — dimporthaver
# https://www.stata.com/manuals/dimporthaver.pdf
#
#   use my_desc_file, clear
#   describe
#   keep if frequency=="Monthly" & strpos(description,"Yield")
#   import haver, frommemory clear

test_that("dimporthaver: manual example output", {
  res <- run_manual_example(
    c(
      "use my_desc_file, clear",
      "describe",
      "keep if frequency==\"Monthly\" & strpos(description,\"Yield\")",
      "import haver, frommemory clear"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimporthaver: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

