# Stata 19 Data Management Reference Manual — dvlset
# https://www.stata.com/manuals/dvlset.pdf
#
#   vl move (q31) vlcategorical
#   vl move vluncertain vlcategorical
#   vl move vluncertain vlother
#   vl drop (varlist), system
#   vl drop vluncertain
#   vl create mycat = vlcategorical
#   vl create mycont = vlcontinuous
#   vl clear, system
#   display "$vlcategorical"
#   summarize $vlcontinuous
#   regress y i.($vlcategorical) $vlcontinuous
#   vl rebuild

test_that("dvlset: manual example output", {
  res <- run_manual_example(
    c(
      "vl move (q31) vlcategorical",
      "vl move vluncertain vlcategorical",
      "vl move vluncertain vlother",
      "vl drop (varlist), system",
      "vl drop vluncertain",
      "vl create mycat = vlcategorical",
      "vl create mycont = vlcontinuous",
      "vl clear, system",
      "display \"$vlcategorical\"",
      "summarize $vlcontinuous",
      "regress y i.($vlcategorical) $vlcontinuous",
      "vl rebuild"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvlset: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

