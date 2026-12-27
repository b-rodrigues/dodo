# Stata 19 Data Management Reference Manual — erase
# https://www.stata.com/manuals/derase.pdf
#
# Example 1:
#   erase mydata
#   erase mydata.dta

test_that("derase: manual example 1 requires the file extension", {
  res <- run_manual_example(
    c(
      "capture noisily erase mydata",
      "erase mydata.dta"
    ),
    files = list("mydata.dta" = c("placeholder"))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file mydata not found")
  expect_manual_output_match(res, "r\\(601\\)")
})

test_that("derase: R oracle checks mydata.dta is removed only by the explicit name", {
  res <- run_manual_example(
    c(
      "capture noisily erase mydata",
      "erase mydata.dta"
    ),
    files = list("mydata.dta" = c("placeholder"))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_false(file.exists(file.path(res$workdir, "mydata.dta")))
})
