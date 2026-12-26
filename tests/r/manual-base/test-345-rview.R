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
      'display "VIEW_MARKER=" 40+2',
      "log close",
      "view mysession.log",
      "help print",
      "help regress"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  log_path <- file.path(res$workdir, "mysession.log")
  expect_true(file.exists(log_path))
  log_lines <- readLines(log_path, warn = FALSE)
  expect_true(
    any(grepl("VIEW_MARKER=42", log_lines, fixed = TRUE)),
    info = paste(log_lines, collapse = "\n")
  )
  expect_manual_output_match(res, "VIEW_MARKER=42")
  # Verify real help/Viewer content rather than echoed `help print` / `help regress`
  expect_manual_output_match(res, "(?i)(print and translate|print.*filename|print a file|syntax\\s+print)")
  expect_manual_output_match(res, "(?i)(linear regression|regress\\s+depvar)")
})
