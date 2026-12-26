# Stata 19 Base Reference Manual — view
# https://www.stata.com/manuals/rview.pdf
#
# Manual examples of commands that display in the Viewer:
#   view mysession.log
#   help print
#   help regress

test_that("view: manual Viewer-command examples", {
  res <- run_manual_example(
    c(
      "log using mysession.log, replace",
      'display "viewer session output"',
      "log close",
      "view mysession.log",
      "help print",
      "help regress"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "mysession.log")))
  expect_manual_output_match(res, "print")
  expect_manual_output_match(res, "regress")
})
