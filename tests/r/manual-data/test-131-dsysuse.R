# Stata 19 Data Management Reference Manual — sysuse
# https://www.stata.com/manuals/dsysuse.pdf
#
# Example loads shipped datasets and shows notes:
#   sysuse dir
#   sysuse lifeexp
#   notes
#   use lifeexp        (fails because it is not in the working directory)

test_that("sysuse: manual example loads shipped dataset and lists notes", {
  res <- run_manual_example(
    c(
      "sysuse dir",
      "sysuse lifeexp",
      "notes",
      "use lifeexp"
    ),
    data = "lifeexp"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "Life expectancy, 1998")
  expect_manual_output_match(res, "file lifeexp\\.dta not found")
  expect_manual_output_match(res, "r\\(601\\)")
})

test_that("sysuse: R oracle validates the lifeexp dataset fixture", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lifeexp")))
  expect_gt(nrow(d), 0L)
  expect_true(any(c("lexp", "gnpcap", "region") %in% names(d)))
})
