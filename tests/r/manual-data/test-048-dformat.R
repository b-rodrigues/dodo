# Stata 19 Data Management Reference Manual — format
# https://www.stata.com/manuals/dformat.pdf
#
# Example 1:
#   use "census10.dta"
#   describe
#   list in 1/8
#   format state %-14s
#   list in 1/8
#   format region %-8.0g
#   list in 1/8
#   format pop %11.0gc
#   list in 1/8
#   format pop %12.0gc
#   list in 1/8
#   format medage %8.1f
#   list in 1/8

test_that("dformat: manual example 1 applies display formats to census10", {
  res <- run_manual_example(
    c(
      "use \"census10.dta\"",
      "describe",
      "list in 1/8",
      "format state %-14s",
      "list in 1/8",
      "format region %-8.0g",
      "list in 1/8",
      "format pop %11.0gc",
      "list in 1/8",
      "format pop %12.0gc",
      "list in 1/8",
      "format medage %8.1f",
      "list in 1/8"
    ),
    data = c("census10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+50")
  expect_manual_output_match(res, "1\\.\\s+Alabama\\s+South\\s+3893888\\s+29\\.3")
  expect_manual_output_match(res, "1\\.\\s+Alabama\\s+South\\s+3,893,888\\s+29\\.3")
  expect_manual_output_match(res, "5\\.\\s+California\\s+West\\s+23667902\\s+29\\.9")
  expect_manual_output_match(res, "5\\.\\s+California\\s+West\\s+23,667,902\\s+29\\.9")
  expect_manual_output_match(res, "7\\.\\s+Connecticut\\s+NE\\s+3,107,576\\s+32\\.0")
})

test_that("dformat: R oracle validates the census10 values being formatted", {
  d <- manual_read_df("census10")
  expect_equal(nrow(d), 50L)
  expect_equal(names(d), c("state", "region", "pop", "medage"))
  expect_equal(d$state[1:8], c("Alabama", "Alaska", "Arizona", "Arkansas",
                               "California", "Colorado", "Connecticut", "Delaware"))
  expect_equal(d$pop[1:8], c(3893888, 401851, 2718215, 2286435,
                             23667902, 2889964, 3107576, 594338))
  expect_equal(d$medage[1:8], c(29.3, 26.1, 29.2, 30.6, 29.9, 28.6, 32, 29.8),
               tolerance = 1e-5)
  expect_equal(format(3893888, big.mark = ",", scientific = FALSE), "3,893,888")
  expect_equal(format(23667902, big.mark = ",", scientific = FALSE), "23,667,902")
  expect_equal(sprintf("%.1f", 32), "32.0")
})
