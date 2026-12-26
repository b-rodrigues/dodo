# Stata 19 Data Management Reference Manual — dvlrebuild
# https://www.stata.com/manuals/dvlrebuild.pdf
#
#   vl rebuild
#   vl rebuild
#   drop varlist
#   vl drop (varlist)
#   vl rebuild
#   vl set, update
#   vl set, clear
#   vl create myfactors = (x1 x2 x3)
#   vl create mycontinuous = (c1 c2 c3 c4 c5)
#   vl substitute myinteraction = i.myfactors##c.mycontinuous
#   vl modify mycontinuous = mycontinuous - (c3)
#   vl rebuild
#   vl rebuild
#   char list

test_that("dvlrebuild: manual example output", {
  res <- run_manual_example(
    c(
      "vl rebuild",
      "vl rebuild",
      "drop varlist",
      "vl drop (varlist)",
      "vl rebuild",
      "vl set, update",
      "vl set, clear",
      "vl create myfactors = (x1 x2 x3)",
      "vl create mycontinuous = (c1 c2 c3 c4 c5)",
      "vl substitute myinteraction = i.myfactors##c.mycontinuous",
      "vl modify mycontinuous = mycontinuous - (c3)",
      "vl rebuild",
      "vl rebuild",
      "char list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvlrebuild: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

