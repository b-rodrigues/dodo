# Stata 19 Data Management Reference Manual — cf
# https://www.stata.com/manuals/dcf.pdf
#
# Example 1 compares the auto data with mydata.dta. The manual's "We might
# see instead" output corresponds to mydata.dta differing from auto.dta in
# mpg (observations 1 and 2 changed to 33) and lacking headroom, displacement,
# and gear_ratio:
#   cf _all using mydata
#   cf _all using mydata, all
#   cf _all using mydata, verbose
# Example 2:
#   cf mpg headroom using mydata

test_that("dcf: manual example reports mismatches and missing variables", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "save mydata, replace",
      "cf _all using mydata",
      "replace mpg = 33 in 1/2",
      "drop headroom displacement gear_ratio",
      "save mydata, replace",
      "use \"auto.dta\", clear",
      "capture noisily cf _all using mydata",
      "capture noisily cf _all using mydata, all",
      "capture noisily cf _all using mydata, verbose",
      "capture noisily cf mpg headroom using mydata"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "mpg:\\s+2\\s+mismatches")
  expect_manual_output_match(res, "headroom:\\s+does not exist in using")
  expect_manual_output_match(res, "displacement:\\s+does not exist in using")
  expect_manual_output_match(res, "gear_ratio:\\s+does not exist in using")
  expect_manual_output_match(res, "make:\\s+match")
  expect_manual_output_match(res, "obs 1\\.\\s+22\\s+in master;\\s+33\\s+in using")
  expect_manual_output_match(res, "obs 2\\.\\s+17\\s+in master;\\s+33\\s+in using")
})

test_that("dcf: R oracle reproduces the manual differences", {
  d <- as.data.frame(manual_auto_df())
  mydata <- d
  mydata$mpg[1:2] <- 33
  mydata$headroom <- NULL
  mydata$displacement <- NULL
  mydata$gear_ratio <- NULL

  common <- intersect(names(d), names(mydata))
  diffs <- vapply(common, function(v) sum(d[[v]] != mydata[[v]], na.rm = TRUE), integer(1))
  expect_equal(unname(diffs[c("mpg")]), 2L)
  expect_true(all(diffs[names(diffs) != "mpg"] == 0L))
  expect_equal(setdiff(names(d), names(mydata)),
               c("headroom", "displacement", "gear_ratio"))
  mismatched <- which(d$mpg != mydata$mpg)
  expect_equal(d$mpg[mismatched], c(22, 17))
  expect_equal(mydata$mpg[mismatched], c(33, 33))
})
