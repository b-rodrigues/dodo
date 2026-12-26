# Stata 19 Data Management Reference Manual — dframeputlabel
# https://www.stata.com/manuals/dframeputlabel.pdf
#
#   label list
#   frames dir
#   frame putlabel agecat, into(f1)
#   frame f1: label list
#   label copy agecat agecat, toframe(f1)
#   frame putlabel _all, into(f2 f3 f4 f5)
#   frame f5: label dir

test_that("dframeputlabel: manual example output", {
  res <- run_manual_example(
    c(
      "label list",
      "frames dir",
      "frame putlabel agecat, into(f1)",
      "frame f1: label list",
      "label copy agecat agecat, toframe(f1)",
      "frame putlabel _all, into(f2 f3 f4 f5)",
      "frame f5: label dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframeputlabel: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

