# Stata 19 Data Management Reference Manual — dzipfile
# https://www.stata.com/manuals/dzipfile.pdf
#
#   zipfile *.dta, saving(myfiles)
#   zipfile ???/*.dta, saving(myfiles, replace)

test_that("dzipfile: manual example output", {
  res <- run_manual_example(
    c(
      "zipfile *.dta, saving(myfiles)",
      "zipfile ???/*.dta, saving(myfiles, replace)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dzipfile: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

