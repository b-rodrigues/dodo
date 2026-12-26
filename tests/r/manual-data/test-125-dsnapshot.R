# Stata 19 Data Management Reference Manual — dsnapshot
# https://www.stata.com/manuals/dsnapshot.pdf
#
#   use "auto.dta"
#   snapshot save, label("before changes")
#   generate gpm = 1/mpg
#   label variable gpm "Gallons per mile"
#   snapshot save, label("after changes")
#   drop gpm
#   snapshot list
#   snapshot restore 2
#   describe gpm

test_that("dsnapshot: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "snapshot save, label(\"before changes\")",
      "generate gpm = 1/mpg",
      "label variable gpm \"Gallons per mile\"",
      "snapshot save, label(\"after changes\")",
      "drop gpm",
      "snapshot list",
      "snapshot restore 2",
      "describe gpm"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "snapshot\\s+1\\s+\\(before\\s+changes\\)\\s+created\\s+at\\s+19\\s+Apr\\s+2024\\s+21:32")
  expect_manual_output_match(res, "snapshot\\s+2\\s+\\(after\\s+changes\\)\\s+created\\s+at\\s+19\\s+Apr\\s+2024\\s+21:34")
})

test_that("dsnapshot: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

