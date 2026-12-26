# Stata 19 Data Management Reference Manual — by
# https://www.stata.com/manuals/dby.pdf
#
# Example 1:
#   use "autornd.dta"
#   keep in 1/20
#   by mpg: egen mean_w = mean(weight)   // not sorted; r(5)
#   sort mpg
#   by mpg: egen mean_w = mean(weight)
#   list

test_that("dby: manual example 1 rejects unsorted data", {
  res <- run_manual_example(
    c(
      "use \"autornd.dta\"",
      "keep in 1/20",
      "by mpg: egen mean_w = mean(weight)"
    ),
    data = c("autornd")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "not\\s+sorted")
})

test_that("dby: manual example 1 computes by-group means after sorting", {
  res <- run_manual_example(
    c(
      "use \"autornd.dta\"",
      "keep in 1/20",
      "sort mpg",
      "by mpg: egen mean_w = mean(weight)",
      "list"
    ),
    data = c("autornd")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cad\\. Eldorado\\s+4000\\s+15\\s+3916\\.667")
  expect_manual_output_match(res, "AMC Spirit\\s+2500\\s+20\\s+3350")
  expect_manual_output_match(res, "Buick Opel\\s+2000\\s+25\\s+2500")
  expect_manual_output_match(res, "Dodge Colt\\s+2000\\s+30\\s+2000")
})

test_that("dby: R oracle reproduces the manual group means", {
  d <- manual_read_df("autornd")
  d20 <- d[1:20, ]
  means <- tapply(d20$weight, d20$mpg, mean)
  expect_equal(as.numeric(means[as.character(c(15, 20, 25, 30))]),
               c(3916.667, 3350, 2500, 2000), tolerance = 1e-4)
  expect_equal(as.integer(table(d20$mpg)), c(6L, 10L, 2L, 2L))
})
