# Stata 19 Data Management Reference Manual — rmdir
# https://www.stata.com/manuals/drmdir.pdf
#
# Examples (Mac and Unix):
#   rmdir myproj
#   rmdir ~/projects/myproj
# Examples (Windows):
#   rmdir c:\projects\myproj
#   rmdir "c:\My Projects\Project 1"

test_that("drmdir: manual Unix example removes myproj", {
  res <- run_manual_example(c(
    "mkdir myproj",
    "shell test -d myproj && echo CREATED",
    "rmdir myproj",
    "shell test ! -d myproj && echo REMOVED"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "CREATED")
  expect_manual_output_match(res, "REMOVED")
})

test_that("drmdir: manual example reports a missing directory", {
  res <- run_manual_example("rmdir myproj")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "myproj")
})

test_that("drmdir: manual example removes a directory containing spaces", {
  res <- run_manual_example(c(
    "mkdir \"My Projects Project 1\"",
    "rmdir \"My Projects Project 1\"",
    "shell test ! -d \"My Projects Project 1\" && echo REMOVEDSPACED"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "REMOVEDSPACED")
})
