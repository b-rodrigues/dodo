# Stata 19 Data Management Reference Manual — mkdir
# https://www.stata.com/manuals/dmkdir.pdf
#
# Examples (Mac and Unix):
#   mkdir myproj
#   mkdir ~/projects/myproj
#
# Examples (Windows):
#   mkdir myproj
#   mkdir c:\projects\myproj
#   mkdir "c:\My Projects\Project 1"

test_that("dmkdir: manual Unix example creates myproj and refuses duplicates", {
  res <- run_manual_example(
    c(
      "mkdir myproj",
      "shell test -d myproj && echo MKDIROK"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "MKDIROK")
})

test_that("dmkdir: manual example reports an existing directory with r(693)", {
  res <- run_manual_example(
    c(
      "mkdir myproj",
      "mkdir myproj"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "myproj")
  expect_manual_output_match(res, "r\\(693\\)")
})

test_that("dmkdir: manual example creates a directory with spaces", {
  res <- run_manual_example(
    c(
      "mkdir \"My Projects Project 1\"",
      "shell test -d \"My Projects Project 1\" && echo SPACEDOK"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "SPACEDOK")
})
