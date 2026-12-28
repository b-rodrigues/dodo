# Stata 19 Data Management Reference Manual — notes
# https://www.stata.com/manuals/dnotes.pdf
#
# Attaching and listing notes:
#   use "auto.dta"
#   note: check reason for missing values in {cmd:rep78}
#   notes
#   note mpg: is the 44 a mistake?     Ask Bob.
#   note mpg: what about the two missing values?
#   notes
#
# Searching and replacing notes:
#   notes search "29 Jan"
#   notes replace _dta in 2: TS check reason for missing values in rep78
#   notes

test_that("dnotes: manual example attaches notes to the dataset and to mpg", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "notes",
    "note: check reason for missing values in {cmd:rep78}",
    "notes",
    "note mpg: is the 44 a mistake?     Ask Bob.",
    "note mpg: what about the two missing values?",
    "notes"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_dta:")
  expect_manual_output_match(res, "1\\.\\s+[Ff]rom Consumer Reports with permission")
  expect_manual_output_match(res, "2\\.\\s+check reason for missing values in rep78")
  expect_manual_output_match(res, "mpg:")
  expect_manual_output_match(res, "1\\.\\s+is the 44 a mistake\\?\\s+Ask Bob\\.")
  expect_manual_output_match(res, "2\\.\\s+what about the two missing values\\?")
})

test_that("dnotes: manual example searches, selects, and replaces notes", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "note: 29 Jan 2024 13:40 check reason for missing values in foreign",
    "notes search \"29 Jan\"",
    "notes dta in 2",
    "notes replace _dta in 2: TS check reason for missing values in rep78",
    "notes",
    "notes mpg"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "2\\.\\s+29 Jan 2024 13:40 check reason for missing values in foreign")
  expect_manual_output_match(res, "\\(note 2 for _dta replaced\\)")
  expect_manual_output_match(res, "2\\.\\s+\\d{1,2} [A-Z][a-z]{2} \\d{4} \\d{2}:\\d{2} check reason for missing values in rep78")
  repl_line <- max(grep("\\(note 2 for _dta replaced\\)", res$lines))
  after_repl <- res$lines[seq.int(repl_line, length(res$lines))]
  expect_false(any(grepl("missing values in foreign", after_repl)))
})

test_that("dnotes: manual example drops notes only when explicitly requested", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "note: temporary note",
    "notes drop dta in 2",
    "notes",
    "notes drop dta",
    "notes"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "[Ff]rom Consumer Reports with permission")
  expect_manual_output_no_match(res, "temporary note")
})
