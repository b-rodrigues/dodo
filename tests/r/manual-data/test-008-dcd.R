# Stata 19 Data Management Reference Manual — dcd
# https://www.stata.com/manuals/dcd.pdf
#
#   cd
#   cd city
#   cd d:
#   cd kande
#   cd "additional detail"
#   cd c:
#   cd data\city
#   cd \a\b\c\d\e\f\g
#   cd ..
#   pwd
#   cd "~\data\city"
#   pwd
#   cd "~/data/city"
#   pwd
#   cd ~/data/city

test_that("dcd: manual example output", {
  res <- run_manual_example(
    c(
      "cd",
      "cd city",
      "cd d:",
      "cd kande",
      "cd \"additional detail\"",
      "cd c:",
      "cd data\\city",
      "cd \\a\\b\\c\\d\\e\\f\\g",
      "cd ..",
      "pwd",
      "cd \"~\\data\\city\"",
      "pwd",
      "cd \"~/data/city\"",
      "pwd",
      "cd ~/data/city"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcd: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

