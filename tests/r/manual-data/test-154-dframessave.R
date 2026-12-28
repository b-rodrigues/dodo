# Stata 19 Data Management Reference Manual — frames save
# https://www.stata.com/manuals/dframessave.pdf
#
# Example 1: Save multiple frames
#   clear all
#   frame create census
#   frame change census
#   sysuse census
#   (1980 Census data by state)
#   frame create housing
#   frame change housing
#   webuse hsng
#   (1980 Census housing data)
#   frames save myframeset, frames(census housing) replace
#   (file myframeset.dtas not found)
#   file myframeset.dtas saved
#
# Example 2: Save linked frames
#   frame create census
#   frame change census
#   sysuse census
#   (1980 Census data by state)
#   frame create housing
#   frame change housing
#   webuse hsng
#   (1980 Census housing data)
#   frlink 1:1 state, frame(census)
#   (all observations in frame housing matched)
#   frames save myframeset, frames(housing) linked
#   file myframeset.dtas saved
#   frame drop census
#   frames save myframeset, frames(housing) linked replace
#   linked frame does not exist
#       Frame census is linked from frame housing, but frame census does not
#       exist. Use option relaxed if you wish to ignore this error and proceed
#       anyway.
#   r(111);
#   frames save datasets, frames(housing) linked replace relaxed
#   (file datasets.dtas not found)
#   file datasets.dtas saved
#
# Example 2 also shows frame pwf and frames describe before saving.

frames_save_setup <- c(
  "clear all",
  "frame create census",
  "frame change census",
  "use \"census.dta\"",
  "frame create housing",
  "frame change housing",
  "use \"hsng.dta\""
)

test_that("dframessave: manual example 1 saves census and housing into one frameset", {
  res <- run_manual_example(
    c(
      frames_save_setup,
      "frames save myframeset, frames(census housing) replace",
      "display \"FIRST=\" r(first)",
      "display \"FRAMES=\" r(frames)",
      "display \"COMP=\" r(complevel)",
      "display \"FN=\" r(fn)"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1980 Census data by state\\)")
  expect_manual_output_match(res, "\\(1980 Census housing data\\)")
  expect_manual_output_match(res, "\\(file myframeset\\.dtas not found\\)")
  expect_manual_output_match(res, "file myframeset\\.dtas saved")
  expect_identical(manual_tag(res, "FRAMES"), "census housing")
  expect_identical(manual_tag(res, "FIRST"), "census")
  expect_identical(manual_num(res, "COMP"), 1)
  expect_match(manual_tag(res, "FN"), "myframeset\\.dtas$")
  expect_true(file.exists(file.path(res$workdir, "myframeset.dtas")))
  expect_gt(file.info(file.path(res$workdir, "myframeset.dtas"))$size, 0)
})

test_that("dframessave: manual example 2 prints current frame and describes linked frames", {
  res <- run_manual_example(
    c(
      frames_save_setup,
      "frame pwf",
      "frlink 1:1 state, frame(census)",
      "frames describe"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(all observations in frame housing matched\\)")
  expect_manual_output_match(res, "\\(current frame is housing\\)")
  expect_manual_output_match(res, "Frame:\\s+census")
  expect_manual_output_match(res, "Frame:\\s+default")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "state\\s+str14\\s+%-14s\\s+State")
  expect_manual_output_match(res, "census\\s+byte\\s+%10\\.0g")
})

test_that("dframessave: manual example 2 linked save fails for missing linked frame then relaxed succeeds", {
  res <- run_manual_example(
    c(
      frames_save_setup,
      "frlink 1:1 state, frame(census)",
      "frames save myframeset, frames(housing) linked replace",
      "frame drop census",
      "frames save myframeset, frames(housing) linked replace"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "file myframeset\\.dtas saved")
  expect_manual_output_match(res, "linked frame does not exist")
  expect_manual_output_match(res, "Frame census is linked from frame housing, but frame census does not exist")
  expect_manual_output_match(res, "Use option relaxed")
  expect_manual_output_match(res, "r\\(111\\)")

  res2 <- run_manual_example(
    c(
      frames_save_setup,
      "frlink 1:1 state, frame(census)",
      "frames save myframeset, frames(housing) linked replace",
      "frame drop census",
      "frames save datasets, frames(housing) linked replace relaxed"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "\\(file datasets\\.dtas not found\\)")
  expect_manual_output_match(res2, "file datasets\\.dtas saved")
  expect_true(file.exists(file.path(res2$workdir, "datasets.dtas")))
  expect_gt(file.info(file.path(res2$workdir, "datasets.dtas"))$size, 0)
})

test_that("dframessave: R oracle validates census and housing data used in the frameset", {
  census <- haven::read_dta(manual_data_path("census"))
  hsng <- haven::read_dta(manual_data_path("hsng"))
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(hsng), c(50L, 12L))
  expect_equal(attr(census, "label"), "1980 Census data by state")
  expect_equal(attr(hsng, "label"), "1980 Census housing data")
  expect_equal(length(unique(census$state)), 50L)
  expect_equal(length(unique(hsng$state)), 50L)
  expect_setequal(hsng$state, census$state)
  expect_true(all(c("state", "state2", "region", "pop") %in% names(census)))
  expect_true(all(c("state", "division", "region", "pop", "popden", "popgrow") %in% names(hsng)))
  expect_false("district" %in% names(census))
})
