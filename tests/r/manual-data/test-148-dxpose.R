# Stata 19 Data Management Reference Manual — xpose
# https://www.stata.com/manuals/dxpose.pdf
#
# Example 1:
#   use "xposexmpl.dta"
#   list
#   xpose, clear varname
#   list
#   xpose, clear
#   list

test_that("dxpose: manual example 1 transposes and restores the county data", {
  res <- run_manual_example(
    c(
      "use \"xposexmpl.dta\"",
      "list",
      "xpose, clear varname",
      "list",
      "xpose, clear",
      "list"
    ),
    data = c("xposexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "county\\s+year1\\s+year2\\s+year3")
  expect_manual_output_match(res, "1\\.\\s+1\\s+57\\.2\\s+11\\.3\\s+19\\.5")
  expect_manual_output_match(res, "2\\.\\s+2\\s+12\\.5\\s+8\\.2\\s+28\\.9")
  expect_manual_output_match(res, "3\\.\\s+3\\s+18\\s+14\\.2\\s+33\\.2")
  expect_manual_output_match(res, "v1\\s+v2\\s+v3\\s+_varname")
  expect_manual_output_match(res, "1\\.\\s+1\\s+2\\s+3\\s+county")
  expect_manual_output_match(res, "2\\.\\s+57\\.2\\s+12\\.5\\s+18\\s+year1")
  expect_manual_output_match(res, "3\\.\\s+11\\.3\\s+8\\.2\\s+14\\.2\\s+year2")
  expect_manual_output_match(res, "4\\.\\s+19\\.5\\s+28\\.9\\s+33\\.2\\s+year3")
  # After xpose, clear (without varname), the original shape returns without _varname.
  expect_manual_output_match(res, "county\\s+year1\\s+year2\\s+year3")
  expect_manual_output_match(res, "1\\.\\s+1\\s+57\\.2\\s+11\\.3\\s+19\\.5")
  second_hdr <- max(grep("county\\s+year1\\s+year2\\s+year3", res$lines))
  after_second <- res$lines[seq.int(second_hdr, length(res$lines))]
  expect_false(any(grepl("_varname", after_second)))
})

test_that("dxpose: manual example 1 second xpose omits _varname", {
  res <- run_manual_example(
    c(
      "use \"xposexmpl.dta\", clear",
      "xpose, clear varname",
      "display \"COLS1=\" \"`c(k)'\"",
      "xpose, clear",
      "describe",
      "list"
    ),
    data = c("xposexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "county\\s+float|county\\s+double|county\\s+int|county\\s+long")
  expect_manual_output_match(res, "year1")
  expect_manual_output_match(res, "year2")
  expect_manual_output_match(res, "year3")
})

test_that("dxpose: R oracle confirms xposexmpl values", {
  d <- manual_read_df("xposexmpl")
  expect_equal(names(d), c("county", "year1", "year2", "year3"))
  expect_equal(d$county, c(1, 2, 3))
  expect_equal(d$year1, c(57.2, 12.5, 18), tolerance = 1e-5)
  expect_equal(d$year2, c(11.3, 8.2, 14.2), tolerance = 1e-5)
  expect_equal(d$year3, c(19.5, 28.9, 33.2), tolerance = 1e-5)
})
