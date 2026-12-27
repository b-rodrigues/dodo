# Stata 19 Data Management Reference Manual — isid
# https://www.stata.com/manuals/disid.pdf
#
# Example 1:
#   use "auto.dta"
#   isid mpg
#   sort mpg
#   by mpg: generate nobs = _N
#   list make mpg if nobs > 1, sepby(mpg)
#
# Example 2:
#   use "grunfeld.dta", clear
#   isid company year
#   tsset company year

test_that("disid: manual example 1 reports that mpg is not a unique identifier", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "isid mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "variable mpg does not uniquely identify the observations")
  expect_manual_output_match(res, "r\\(459\\)")
})

test_that("disid: manual example 1 lists the duplicate mpg observations", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sort mpg",
      "by mpg: generate nobs = _N",
      "list make mpg if nobs > 1, sepby(mpg)",
      "display \"NDUP=\" _N"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Linc\\. Continental\\s+12")
  expect_manual_output_match(res, "Linc\\. Mark V\\s+12")
  expect_manual_output_match(res, "Dodge Colt\\s+30")
  expect_manual_output_match(res, "Mazda GLC\\s+30")
  expect_manual_output_match(res, "Subaru\\s+35")
  expect_manual_output_match(res, "Datsun 210\\s+35")
  expect_identical(manual_num(res, "NDUP"), 74)
})

test_that("disid: manual example 2 confirms panel identifiers and tsset", {
  res <- run_manual_example(
    c(
      "use \"grunfeld.dta\", clear",
      "isid company year",
      "tsset company year"
    ),
    data = c("grunfeld")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Panel variable:\\s+company \\(strongly balanced\\)")
  expect_manual_output_match(res, "Time variable:\\s+year, 1935 to 1954")
  expect_manual_output_match(res, "Delta:\\s+1 year")
})

test_that("disid: R oracle confirms the duplicate counts in auto", {
  d <- manual_read_df("auto")
  dup <- d[d$mpg %in% d$mpg[duplicated(d$mpg)], c("make", "mpg")]
  expect_equal(nrow(dup), 70L)
  expect_equal(sum(dup$mpg == 12), 2L)
  expect_equal(sum(dup$mpg == 30), 2L)
  expect_equal(sum(dup$mpg == 35), 2L)

  g <- manual_read_df("grunfeld")
  expect_equal(nrow(g), 200L)
  expect_equal(length(unique(g$company)), 10L)
  expect_equal(range(g$year), c(1935, 1954))
  expect_false(anyDuplicated(g[c("company", "year")]) > 0)
})
