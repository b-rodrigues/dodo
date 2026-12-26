# Stata 19 Data Management Reference Manual — frames modify
# https://www.stata.com/manuals/dframesmodify.pdf
#
# Example 1: Modify an existing frame in the frameset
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
#   drop popden popgrow
#   frames modify using myframeset, add(housing, replace)
#   frame housing replaced
#   file myframeset.dtas saved
#
# Quick start:
#   frames modify using myframeset, add(A B C)
#   frames modify using myframeset, drop(A B)

frames_modify_setup <- c(
  "frame create census",
  "frame change census",
  "use \"census.dta\"",
  "frame create housing",
  "frame change housing",
  "use \"hsng.dta\""
)

test_that("dframesmodify: manual example replaces an existing frame in the frameset", {
  res <- run_manual_example(
    c(
      frames_modify_setup,
      "frlink 1:1 state, frame(census)",
      "frames save myframeset, frames(housing) linked",
      "drop popden popgrow",
      "frames modify using myframeset, add(housing, replace)",
      "display \"REPLACED=\" r(replaced)",
      "display \"MFN=\" r(fn)",
      "frames describe using myframeset"
    ),
    data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1980 Census data by state\\)")
  expect_manual_output_match(res, "\\(1980 Census housing data\\)")
  expect_manual_output_match(res, "\\(all observations in frame housing matched\\)")
  expect_manual_output_match(res, "file myframeset\\.dtas saved")
  expect_manual_output_match(res, "frame housing replaced")
  expect_manual_output_match(res, "Variables:\\s+11")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "Frame:\\s+census")
  expect_identical(manual_tag(res, "REPLACED"), "housing")
  expect_match(manual_tag(res, "MFN"), "myframeset\\.dtas$")
  expect_true(file.exists(file.path(res$workdir, "myframeset.dtas")))
  expect_gt(file.info(file.path(res$workdir, "myframeset.dtas"))$size, 0)
})

test_that("dframesmodify: quick-start add appends new frames to the frameset", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "frame rename default f1",
    "frame create f2",
    "frame f2: use \"auto.dta\"",
    "frame create f3",
    "frame f3: use \"auto.dta\"",
    "frames save myframeset, frames(f1 f2)",
    "frame create f4",
    "frame f4: use \"auto.dta\"",
    "frames modify using myframeset, add(f3 f4)",
    "display \"ADDED=\" r(added)",
    "frames describe using myframeset"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Frame:\\s+f1")
  expect_manual_output_match(res, "Frame:\\s+f2")
  expect_manual_output_match(res, "Frame:\\s+f3")
  expect_manual_output_match(res, "Frame:\\s+f4")
  added <- manual_tag(res, "ADDED")
  expect_match(added, "f3")
  expect_match(added, "f4")
})

test_that("dframesmodify: quick-start drop removes frames from the frameset", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "frame rename default f1",
    "frame create f2",
    "frame f2: use \"auto.dta\"",
    "frame create f3",
    "frame f3: use \"auto.dta\"",
    "frames save myframeset, frames(f1 f2 f3)",
    "frames modify using myframeset, drop(f2)",
    "display \"DROPPED=\" r(dropped)",
    "frames describe using myframeset"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Frame:\\s+f1")
  expect_manual_output_match(res, "Frame:\\s+f3")
  expect_manual_output_no_match(res, "Frame:\\s+f2\\b")
  expect_identical(manual_tag(res, "DROPPED"), "f2")
})

test_that("dframesmodify: R oracle validates census and housing source data", {
  census <- haven::read_dta(manual_data_path("census"))
  hsng <- haven::read_dta(manual_data_path("hsng"))
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(hsng), c(50L, 12L))
  expect_equal(attr(census, "label"), "1980 Census data by state")
  expect_equal(attr(hsng, "label"), "1980 Census housing data")
  expect_true(all(hsng$state %in% census$state))
  expect_equal(length(unique(hsng$state)), 50L)
  expect_true(all(c("popden", "popgrow") %in% names(hsng)))
  expect_equal(length(names(hsng)) - 2L + 1L, 11L) # minus two dropped, plus link var
})
