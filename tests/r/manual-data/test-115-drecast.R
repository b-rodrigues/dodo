# Stata 19 Data Management Reference Manual — recast
# https://www.stata.com/manuals/drecast.pdf
#
# Example 1:
#   use "auto.dta"
#   describe headroom
#   recast int headroom
#   describe mpg
#   recast byte mpg
#   describe mpg
#   describe make
#   recast str16 make
#   recast str20 make
#   describe make

test_that("drecast: manual example 1 protects unsafe recasts and promotes safely", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "describe headroom",
    "recast int headroom",
    "describe mpg",
    "recast byte mpg",
    "describe mpg",
    "describe make",
    "recast str16 make",
    "recast str20 make",
    "describe make"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "headroom\\s+float\\s+%6\\.1f\\s+Headroom \\(in\\.\\)")
  expect_manual_output_match(res, "headroom: 37 values would be changed; not changed")
  expect_manual_output_match(res, "mpg\\s+int\\s+%8\\.0g\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "mpg\\s+byte\\s+%8\\.0g\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "make\\s+str18\\s+%-18s\\s+Make and model")
  expect_manual_output_match(res, "make: 2 values would be changed; not changed")
  expect_manual_output_match(res, "make\\s+str20\\s+%-20s\\s+Make and model")
})

test_that("drecast: manual example force bypasses the safety check", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "recast int headroom, force",
    "describe headroom",
    "recast str16 make, force",
    "describe make"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "headroom\\s+int\\s+%6\\.1f")
  expect_manual_output_match(res, "make\\s+str16\\s+%-16s")
})

test_that("drecast: R oracle confirms the storage types and value counts", {
  d <- haven::read_dta(file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  ))
  expect_equal(sum(d$headroom != as.integer(d$headroom), na.rm = TRUE), 37L)
  expect_equal(sum(nchar(as.character(d$make)) > 16, na.rm = TRUE), 2L)
  expect_equal(tail(sort(nchar(as.character(d$make))), 2), c(17, 17))
})
