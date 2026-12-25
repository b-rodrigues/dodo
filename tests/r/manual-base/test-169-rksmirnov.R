# Stata 19 Base Reference Manual — ksmirnov
# https://www.stata.com/manuals/rksmirnov.pdf
#
# Example 1 two-sample Kolmogorov-Smirnov test on ksxmpl:
#   list
#   ksmirnov x, by(group)
#   ksmirnov x, by(group) exact
# Example 2 one-sample test against a normal distribution:
#   summarize x
#   ksmirnov x = normal((x-4.571429)/3.457222)

test_that("ksmirnov: manual example 1 two-sample test asymptotic and exact", {
  res <- run_manual_example(
    c(
      'use "ksxmpl.dta", clear',
      "list",
      "ksmirnov x, by(group)",
      "ksmirnov x, by(group) exact"
    ),
    data = "ksxmpl"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample Kolmogorov- Smirnov test for equality of distribution functions")
  expect_manual_output_match(res, "Smaller group\\s+D\\s+p-value")
  expect_manual_output_match(res, "1\\s+0\\.5000\\s+0\\.424")
  expect_manual_output_match(res, "2\\s+-0\\.1667\\s+0\\.909")
  expect_manual_output_match(res, "Combined K-S\\s+0\\.5000\\s+0\\.785")
  expect_manual_output_match(res, "Smaller group\\s+D\\s+p-value\\s+Exact")
  expect_manual_output_match(res, "Combined K-S\\s+0\\.5000\\s+0\\.785\\s+0\\.657")
})

test_that("ksmirnov: manual example 2 one-sample test against normal", {
  res <- run_manual_example(
    c(
      'use "ksxmpl.dta", clear',
      "summarize x",
      "ksmirnov x = normal((x-4.571429)/3.457222)"
    ),
    data = "ksxmpl"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "x\\s+7\\s+4\\.571429\\s+3\\.457222\\s+0\\s+10")
  expect_manual_output_match(res, "One-sample Kolmogorov- Smirnov test against theoretical distribution")
  expect_manual_output_match(res, "normal\\(\\(x-4\\.571429\\)/3\\.457222\\)")
  expect_manual_output_match(res, "x\\s+0\\.1650\\s+0\\.683")
  expect_manual_output_match(res, "Cumulative\\s+-0\\.1250\\s+0\\.803")
  expect_manual_output_match(res, "Combined K-S\\s+0\\.1650\\s+0\\.991")
})

test_that("ksmirnov: R oracle reproduces KS statistics", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ksxmpl")))
  expect_equal(dim(d), c(7L, 2L))
  expect_equal(unname(as.numeric(d$x)), c(2, 0, 3, 4, 5, 8, 10))
  expect_equal(as.integer(table(d$group)), c(3L, 4L))

  x1 <- d$x[d$group == 1]
  x2 <- d$x[d$group == 2]
  grid <- sort(unique(d$x))
  diff_ecdf <- vapply(grid, function(v) mean(x1 <= v) - mean(x2 <= v), numeric(1))
  expect_equal(max(diff_ecdf), 0.5)
  expect_equal(min(diff_ecdf), -1 / 6, tolerance = 1e-12)
  expect_equal(max(abs(diff_ecdf)), 0.5)

  exact_p <- suppressWarnings(ks.test(x1, x2, exact = TRUE)$p.value)
  expect_equal(round(exact_p, 3), 0.657)

  Fn <- function(v) pnorm((v - 4.571429) / 3.457222)
  expect_equal(mean(d$x), 4.571429, tolerance = 5e-7)
  expect_equal(sd(d$x), 3.457222, tolerance = 5e-7)
  dplus <- max(sapply(grid, function(v) mean(d$x <= v) - Fn(v)))
  dminus <- min(sapply(grid, function(v) mean(d$x < v) - Fn(v)))
  expect_equal(round(dplus, 4), 0.1650)
  expect_equal(round(dminus, 4), -0.1250)
})
