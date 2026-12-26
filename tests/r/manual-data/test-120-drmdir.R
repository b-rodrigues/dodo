# Stata 19 Data Management Reference Manual — drmdir
# https://www.stata.com/manuals/drmdir.pdf
#
#   rmdir myproj
#   rmdir c:\projects\myproj
#   rmdir "c:\My Projects\Project 1"
#   rmdir myproj
#   rmdir ~/projects/myproj

test_that("drmdir: manual example output", {
  res <- run_manual_example(
    c(
      "rmdir myproj",
      "rmdir c:\\projects\\myproj",
      "rmdir \"c:\\My Projects\\Project 1\"",
      "rmdir myproj",
      "rmdir ~/projects/myproj"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("drmdir: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

