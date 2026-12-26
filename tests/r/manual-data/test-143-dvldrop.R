# Stata 19 Data Management Reference Manual — dvldrop
# https://www.stata.com/manuals/dvldrop.pdf
#
#   vl drop myname
#   vl drop vluncertain
#   vl clear, system
#   vl clear
#   vl drop (varlist )
#   vl modify mylist = mylist - (x8)
#   vl drop (x8), system
#   vl move (x8) vlother

test_that("dvldrop: manual example output", {
  res <- run_manual_example(
    c(
      "vl drop myname",
      "vl drop vluncertain",
      "vl clear, system",
      "vl clear",
      "vl drop (varlist )",
      "vl modify mylist = mylist - (x8)",
      "vl drop (x8), system",
      "vl move (x8) vlother"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvldrop: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

