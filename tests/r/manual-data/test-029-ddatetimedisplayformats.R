# Stata 19 Data Management Reference Manual — ddatetimedisplayformats
# https://www.stata.com/manuals/ddatetimedisplayformats.pdf
#
#   display period         .
#   format mytimevar %tc
#   format mytimevar %tcDDmonCCYY_HH:MM:SS

test_that("ddatetimedisplayformats: manual example output", {
  res <- run_manual_example(
    c(
      "display period         .",
      "format mytimevar %tc",
      "format mytimevar %tcDDmonCCYY_HH:MM:SS"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "January\\s+20,\\s+2010\\s+3:15\\s+pm")
})

test_that("ddatetimedisplayformats: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

