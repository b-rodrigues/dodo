# Stata 19 Data Management Reference Manual — frame pwf
# https://www.stata.com/manuals/dframepwf.pdf
#
# Example 1:
#   sysuse auto
#   frame pwf
#   frame create cars
#   frame change cars
#   pwf

test_that("dframepwf: manual example 1 reports the current frame", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "frame pwf",
    "display \"FRAME_DEFAULT=\" r(currentframe)",
    "frame create cars",
    "frame change cars",
    "pwf",
    "display \"FRAME_CARS=\" r(currentframe)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1978 automobile data\\)")
  expect_manual_output_match(res, "\\(current frame is default\\)")
  expect_manual_output_match(res, "\\(current frame is cars\\)")
  expect_identical(manual_tag(res, "FRAME_DEFAULT"), "default")
  expect_identical(manual_tag(res, "FRAME_CARS"), "cars")
})

test_that("dframepwf: R oracle confirms the auto dataset metadata label", {
  d <- haven::read_dta(manual_data_path("auto"))
  expect_equal(attr(d, "label"), "1978 automobile data")
  expect_equal(nrow(d), 74L)
})
