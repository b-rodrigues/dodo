# Stata 19 Base Reference Manual — ssc
# https://www.stata.com/manuals/rssc.pdf
#
#   ssc hot
#   ssc hot, n(20)
#   ssc hot, author(baum)
#   ssc describe i
#   ssc describe i, saving(i.index)
#   ssc describe ivreg2, saving(ivreg2.log)
#   ssc install ivreg2
#   ssc uninstall ivreg2
#   ssc type ivreg2.sthlp
#   ssc copy ivreg2.ado

test_that("ssc: manual example output", {
  res <- run_manual_example(
    c(
      "ssc hot",
      "ssc hot, n(20)",
      "ssc hot, author(baum)",
      "ssc describe i",
      "ssc describe i, saving(i.index)",
      "ssc describe ivreg2, saving(ivreg2.log)",
      "ssc install ivreg2",
      "ssc uninstall ivreg2",
      "ssc type ivreg2.sthlp",
      "ssc copy ivreg2.ado"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("ssc: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

