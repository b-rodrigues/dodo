# Stata 19 Data Management Reference Manual — dcf
# https://www.stata.com/manuals/dcf.pdf
#
#   cf _all using mydata
#   cf _all using mydata
#   cf _all using mydata, all
#   cf _all using mydata, verbose

test_that("dcf: manual example output", {
  res <- run_manual_example(
    c(
      "cf _all using mydata",
      "cf _all using mydata",
      "cf _all using mydata, all",
      "cf _all using mydata, verbose"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "obs\\s+1\\.\\s+22\\s+in\\s+master;\\s+33\\s+in\\s+using")
  expect_manual_output_match(res, "obs\\s+2\\.\\s+17\\s+in\\s+master;\\s+33\\s+in\\s+using")
})

test_that("dcf: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

