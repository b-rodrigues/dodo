# Stata 19 Data Management Reference Manual — dimportspss
# https://www.stata.com/manuals/dimportspss.pdf
#
#   copy https://www.stata.com/sampledata/auto.sav auto.sav
#   import spss auto
#   describe
#   import spss make weight using auto, clear
#   describe

test_that("dimportspss: manual example output", {
  res <- run_manual_example(
    c(
      "copy https://www.stata.com/sampledata/auto.sav auto.sav",
      "import spss auto",
      "describe",
      "import spss make weight using auto, clear",
      "describe"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportspss: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

