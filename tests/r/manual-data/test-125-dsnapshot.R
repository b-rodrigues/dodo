# Stata 19 Data Management Reference Manual — snapshot
# https://www.stata.com/manuals/dsnapshot.pdf
#
# Example 1:
#   use "auto.dta"
#   snapshot save, label("before changes")
#   generate gpm = 1/mpg
#   label variable gpm "Gallons per mile"
#   snapshot save, label("after changes")
#   drop gpm
#   snapshot list
#   snapshot restore 2
#   describe gpm

test_that("dsnapshot: manual example 1 saves, lists, and restores snapshots", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "snapshot save, label(\"before changes\")",
    "display \"S1=\" r(snapshot)",
    "generate gpm = 1/mpg",
    "label variable gpm \"Gallons per mile\"",
    "snapshot save, label(\"after changes\")",
    "display \"S2=\" r(snapshot)",
    "drop gpm",
    "snapshot list",
    "snapshot restore 2",
    "describe gpm"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "snapshot 1 \\(before changes\\) created at \\d{1,2} [A-Z][a-z]{2} \\d{4} \\d{2}:\\d{2}")
  expect_manual_output_match(res, "snapshot 2 \\(after changes\\) created at \\d{1,2} [A-Z][a-z]{2} \\d{4} \\d{2}:\\d{2}")
  expect_identical(manual_num(res, "S1"), 1)
  expect_identical(manual_num(res, "S2"), 2)
  expect_manual_output_match(res, "gpm\\s+float\\s+%9\\.0g\\s+Gallons per mile")
})

test_that("dsnapshot: R oracle confirms auto values used by snapshots", {
  d <- manual_read_df("auto")
  expect_equal(d$mpg[1], 22)
  expect_equal(1 / d$mpg[1], 1 / 22, tolerance = 1e-12)
  expect_equal(nrow(d), 74L)
})
