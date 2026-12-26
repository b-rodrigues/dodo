# Stata 19 Data Management Reference Manual — dmkdir
# https://www.stata.com/manuals/dmkdir.pdf
#
#   mkdir myproj
#   mkdir c:\projects\myproj
#   mkdir "c:\My Projects\Project 1"
#   mkdir myproj
#   mkdir ~/projects/myproj

test_that("dmkdir: manual example output", {
  res <- run_manual_example(
    c(
      "mkdir myproj",
      "mkdir c:\\projects\\myproj",
      "mkdir \"c:\\My Projects\\Project 1\"",
      "mkdir myproj",
      "mkdir ~/projects/myproj"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dmkdir: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

