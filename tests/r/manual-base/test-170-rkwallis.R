# Stata 19 Base Reference Manual — kwallis
# https://www.stata.com/manuals/rkwallis.pdf
#
# Example 1 tests equality of median age distributions across four regions:
#   use https://www.stata-press.com/data/r19/census
#   kwallis medage, by(region)

test_that("kwallis: manual example 1 Kruskal-Wallis rank test", {
  res <- run_manual_example(
    c(
      'use "census.dta", clear',
      "kwallis medage, by(region)"
    ),
    data = "census"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Kruskal-\\s*Wallis equality-of-populations rank test")
  expect_manual_output_match(res, "region\\s+Obs\\s+Rank sum")
  expect_manual_output_match(res, "1\\s+9\\s+376\\.50")
  expect_manual_output_match(res, "2\\s+12\\s+294\\.00")
  expect_manual_output_match(res, "3\\s+16\\s+398\\.00")
  expect_manual_output_match(res, "4\\s+13\\s+206\\.50")
  expect_manual_output_match(res, "chi2\\(3\\) = 17\\.041")
  expect_manual_output_match(res, "Prob = 0\\.0007")
  expect_manual_output_match(res, "chi2\\(3\\) with ties = 17\\.062")
})

test_that("kwallis: R oracle reproduces rank sums and chi-square statistics", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census")))
  expect_equal(nrow(d), 50)
  expect_equal(as.integer(table(d$region)), c(9L, 12L, 16L, 13L))

  r <- rank(d$medage)
  n <- nrow(d)
  rank_sums <- tapply(r, d$region, sum)
  expect_equal(as.numeric(rank_sums), c(376.5, 294.0, 398.0, 206.5))

  h <- 12 / (n * (n + 1)) * sum(rank_sums^2 / table(d$region)) - 3 * (n + 1)
  expect_equal(round(h, 3), 17.041)
  expect_equal(round(pchisq(h, 3, lower.tail = FALSE), 4), 0.0007)

  s2 <- 1 / (n - 1) * (sum(r^2) - n * (n + 1)^2 / 4)
  h_adj <- 1 / s2 * (sum(rank_sums^2 / table(d$region)) - n * (n + 1)^2 / 4)
  expect_equal(round(h_adj, 3), 17.062)
})
