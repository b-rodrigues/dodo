# Stata 19 Data Management Reference Manual — cd
# https://www.stata.com/manuals/dcd.pdf
#
# The manual's worked examples show platform-specific directory navigation.
# The Unix section shows:
#   pwd
#   cd ~/data/city
#   pwd
# and then moving to a subdirectory and back with cd .. . We exercise the same
# commands using a directory layout created in the test workdir.

test_that("dcd: manual Unix cd/pwd example changes and reports directory", {
  res <- run_manual_example(
    c(
      "pwd",
      "cd mydir/myfolder",
      "pwd",
      "cd ..",
      "pwd"
    ),
    files = list("mydir/myfolder/.keep" = character()),
    ignore_cd = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mydir/myfolder\\s*$")
  expect_manual_output_match(res, "mydir\\s*$")
})

test_that("dcd: manual pwd output matches the workdir", {
  res <- run_manual_example(
    c(
      "pwd",
      "cd mydir/myfolder",
      "pwd"
    ),
    files = list("mydir/myfolder/.keep" = character()),
    ignore_cd = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(trimws(res$lines) == normalizePath(res$workdir)))
  expect_true(any(grepl("mydir/myfolder/?$", trimws(res$lines))))
})
