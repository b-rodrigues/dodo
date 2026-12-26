# Stata 19 Data Management Reference Manual — ds
# https://www.stata.com/manuals/dds.pdf
#
# Example 1:
#   use "educ3.dta"
#   ds
# Example 2:
#   ds p*
#   ds popcol-clfue
# Example 3:
#   ds, alpha

test_that("dds: manual examples list all vars, wildcard/dash ranges, and alpha order", {
  res <- run_manual_example(
    c(
      "use \"educ3.dta\"",
      "ds",
      "ds p*",
      "ds popcol-clfue",
      "ds, alpha"
    ),
    data = c("educ3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "fips\\s+popcol\\s+medhhinc\\s+tlf\\s+emp\\s+clfbls\\s+z")
  expect_manual_output_match(res, "crimes\\s+perhspls\\s+medfinc\\s+clf\\s+empmanuf\\s+clfuebls\\s+adjinc")
  expect_manual_output_match(res, "pcrimes\\s+pophspls\\s+perhspls\\s+prcolhs\\s+pop18pls\\s+pertrade\\s+perother")
  expect_manual_output_match(res, "pop25pls\\s+popcol\\s+perclpls\\s+perwhite\\s+perman\\s+perserv")
  expect_manual_output_match(res, "popcol\\s+perclpls\\s+medage\\s+medhhinc\\s+state\\s+region\\s+tlf\\s+clffem")
  expect_manual_output_match(res, "perhspls\\s+prcolhs\\s+perwhite\\s+medfinc\\s+division\\s+dc\\s+clf\\s+clfue")
  expect_manual_output_match(res, "adjinc\\s+crimes\\s+empmanuf\\s+famwsamp\\s+osigindp\\s+perserv\\s+pophspls")
  expect_manual_output_match(res, "clf\\s+crimrate\\s+empself\\s+fips\\s+pcrimes\\s+pertrade\\s+prcolhs")
})

test_that("dds: R oracle reproduces the educ3 variable name selections", {
  raw <- haven::read_dta(manual_data_path("educ3"))
  expect_equal(ncol(raw), 42L)
  expect_equal(length(grep("^p", names(raw))), 13L)
  first <- match("popcol", names(raw))
  last <- match("clfue", names(raw))
  expect_equal(last - first + 1L, 16L)
  expect_equal(length(names(raw)), 42L)
  expect_equal(sort(names(raw))[1], "adjinc")
  expect_equal(tail(sort(names(raw)), 1), "z")
})
