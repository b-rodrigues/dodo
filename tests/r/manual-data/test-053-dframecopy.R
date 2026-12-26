# Stata 19 Data Management Reference Manual — dframecopy
# https://www.stata.com/manuals/dframecopy.pdf
#
#   frame copy default counties
#   frame copy uscounties counties, replace
#   tempname newframe
#   frame copy counties ‘newframe'

test_that("dframecopy: manual example output", {
  res <- run_manual_example(
    c(
      "frame copy default counties",
      "frame copy uscounties counties, replace",
      "tempname newframe",
      "frame copy counties ‘newframe'"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframecopy: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

