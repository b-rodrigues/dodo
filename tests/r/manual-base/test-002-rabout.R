# Stata 19 Base Reference Manual — about
# https://www.stata.com/manuals/rabout.pdf
#
# Manual example: `about` displays the Stata version, copyright notice, usable
# memory (on Windows), license type, serial number, and licensee. The example in
# the manual shows a Windows StataNow/MP 19.5 installation; this test asserts
# the platform-independent informational fields documented for Stata 19.

test_that("about: manual example displays Stata version and license information", {
  res <- run_do_string("about", quiet = FALSE)
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Stata(Now)?/(MP|SE|BE) 19")
  expect_manual_output_match(res, "Copyright 1985(–|-|-)2025 StataCorp")
  expect_manual_output_match(res, "Total usable memory:")
  expect_manual_output_match(res, "Stata license:")
  expect_manual_output_match(res, "Serial number:")
  expect_manual_output_match(res, "Licensed to:")
})

test_that("about: R oracle validates the documented informational field contract", {
  # `about` reports static system metadata rather than computed statistics. The
  # R oracle verifies that Dodo's output exposes the same field set as the
  # manual example, parsed independently from its raw output lines.
  res <- run_do_string("about", quiet = FALSE)
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  fields <- c(
    version = "Stata(Now)?/(MP|SE|BE) 19",
    copyright = "Copyright 1985(–|-|-)2025 StataCorp",
    memory = "Total usable memory:",
    license = "Stata license:",
    serial = "Serial number:",
    licensed_to = "Licensed to:"
  )
  observed <- vapply(
    fields,
    function(pattern) any(grepl(pattern, res$lines, perl = TRUE)),
    logical(1)
  )

  expect_true(
    all(observed),
    info = paste(
      "Missing about fields:", paste(names(fields)[!observed], collapse = ", "),
      "\n--- Dodo output ---\n", res$output
    )
  )
})
