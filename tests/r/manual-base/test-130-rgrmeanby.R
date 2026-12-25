# Stata 19 Base Reference Manual — grmeanby
# https://www.stata.com/manuals/rgrmeanby.pdf
#
# Example 1 graphs means of mpg by foreign, rep77, rep78, and make on auto1.dta:
#   grmeanby foreign rep77 rep78 make, sum(mpg)
# and the same graph using medians:
#   grmeanby foreign rep77 rep78 make, sum(mpg) median

test_that("grmeanby: manual example 1 means and medians by categorical variables", {
  res <- run_manual_example(
    c(
      'use "auto1.dta", clear',
      "grmeanby foreign rep77 rep78 make, sum(mpg)",
      "grmeanby foreign rep77 rep78 make, sum(mpg) median"
    ),
    data = "auto1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
})

test_that("grmeanby: R oracle validates auto1 categories and grouped summaries", {
  auto1 <- as.data.frame(haven::read_dta(manual_data_path("auto1")))
  expect_equal(dim(auto1), c(74, 18))
  expect_true(all(c("foreign", "rep77", "rep78", "make", "mpg") %in% names(auto1)))
  expect_equal(length(unique(auto1$foreign)), 2)
  expect_equal(length(unique(na.omit(auto1$rep77))), 5)
  expect_equal(length(unique(na.omit(auto1$rep78))), 5)
  expect_equal(length(unique(auto1$make)), 23)
  expect_true(all(is.finite(auto1$mpg)))

  foreign_means <- tapply(auto1$mpg, auto1$foreign, mean)
  expect_equal(length(foreign_means), 2)
  expect_equal(sum(!is.na(auto1$mpg)), 74)
})
