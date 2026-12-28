# Stata 19 Data Management Reference Manual — frames use
# https://www.stata.com/manuals/dframesuse.pdf
#
# Example 1:
#   clear frames
#   sysuse census
#   (1980 Census data by state)
#   frame rename default census
#   frame create housing
#   frame change housing
#   webuse hsng
#   (1980 Census housing data)
#   frames save myframeset, frames(census housing) replace
#   (file myframeset.dtas not found)
#   file myframeset.dtas saved
#   clear all
#   frames use myframeset
#     census   50 x 13; 1980 Census data by state
#     housing 50 x 12; 1980 Census housing data
#   pwf
#     (current frame is default)
#   frames describe
#
# Conflict example:
#   clear frames
#   sysuse census, clear
#   (1980 Census data by state)
#   frame rename default census
#   frames use myframeset.dtas
#   frames in memory are in conflict with frames on disk
#       Frame census is already in memory. Specify option clear to clear all
#       frames or option replace to replace only the frames in conflict.
#   r(4);
#
# Options:
#   frames use myframeset, clear
#   frames use myframeset, replace
#   frames use myframeset, frames(census)

frames_use_setup <- c(
  "clear frames",
  "use \"census.dta\"",
  "frame rename default census",
  "frame create housing",
  "frame change housing",
  "use \"hsng.dta\"",
  "frames save myframeset, frames(census housing) replace"
)

test_that("dframesuse: manual example 1 loads all saved frames into memory as default remains current", {
  res <- run_manual_example(
    c(
      frames_use_setup,
      "clear all",
      "frames use myframeset",
      "display \"FRAMES=\" r(frames)",
      "display \"FN=\" r(fn)",
      "pwf",
      "frames describe"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1980 Census data by state\\)")
  expect_manual_output_match(res, "\\(1980 Census housing data\\)")
  expect_manual_output_match(res, "\\(file myframeset\\.dtas not found\\)")
  expect_manual_output_match(res, "file myframeset\\.dtas saved")
  expect_manual_output_match(res, "census\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res, "housing\\s+50 x 12;\\s+1980 Census housing data")
  expect_manual_output_match(res, "\\(current frame is default\\)")
  expect_manual_output_match(res, "Frame:\\s+census")
  expect_manual_output_match(res, "Frame:\\s+default")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "Observations:\\s+50\\s+1980 Census data by state")
  expect_manual_output_match(res, "Observations:\\s+50\\s+1980 Census housing data")
  expect_manual_output_match(res, "Variables:\\s+13")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_match(manual_tag(res, "FRAMES"), "census")
  expect_match(manual_tag(res, "FRAMES"), "housing")
  expect_match(manual_tag(res, "FN"), "myframeset\\.dtas$")
})

test_that("dframesuse: manual example reports conflict when a frame in memory has the same name", {
  res <- run_manual_example(
    c(
      frames_use_setup,
      "clear frames",
      "use \"census.dta\", clear",
      "frame rename default census",
      "frames use myframeset.dtas"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "frames in memory are in conflict with frames on disk")
  expect_manual_output_match(res, "Frame census is already in memory")
  expect_manual_output_match(res, "Specify option clear to clear all")
  expect_manual_output_match(res, "option replace to replace only the frames in conflict")
  expect_manual_output_match(res, "r\\(4\\)")
})

test_that("dframesuse: clear option replaces all frames and makes the saved first frame current", {
  res <- run_manual_example(
    c(
      frames_use_setup,
      "clear frames",
      "use \"census.dta\"",
      "frame rename default census",
      "frames use myframeset, clear",
      "pwf",
      "frames dir"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(current frame is census\\)")
  expect_manual_output_match(res, "census\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res, "housing\\s+50 x 12;\\s+1980 Census housing data")
  expect_manual_output_no_match(res, "default\\s+0 x 0")
})

test_that("dframesuse: frames() option loads only requested frames and replace overwrites conflicts", {
  res <- run_manual_example(
    c(
      frames_use_setup,
      "clear all",
      "frames use myframeset, frames(census)",
      "pwf",
      "frames dir"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(current frame is default\\)")
  expect_manual_output_match(res, "census\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_no_match(res, "\\bhousing\\s+50 x 12")

  res2 <- run_manual_example(
    c(
      frames_use_setup,
      "clear frames",
      "frame create housing",
      "frame create other",
      "frames use myframeset, replace",
      "frames dir"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "census\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res2, "housing\\s+50 x 12;\\s+1980 Census housing data")
  expect_manual_output_match(res2, "other\\s+0 x 0\\b")
})

test_that("dframesuse: R oracle validates the census and housing data stored in the frameset", {
  census <- haven::read_dta(manual_data_path("census"))
  hsng <- haven::read_dta(manual_data_path("hsng"))
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(hsng), c(50L, 12L))
  expect_equal(attr(census, "label"), "1980 Census data by state")
  expect_equal(attr(hsng, "label"), "1980 Census housing data")
  expect_equal(length(unique(census$state)), 50L)
  expect_equal(length(unique(hsng$state)), 50L)
  expect_setequal(census$state, hsng$state)
})
