# Stata 19 Base Reference Manual — level
# https://www.stata.com/manuals/rlevel.pdf
#
# Example 1 changes the default confidence level and shows it with ci means:
#   ci means mpg
#   ci means mpg, level(90)
#   set level 90
#   ci means mpg

test_that("level: manual example 1 default and 90% confidence intervals", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ci means mpg",
      "ci means mpg, level(90)",
      "set level 90",
      "ci means mpg",
      'display "CLEVEL=" c(level)',
      "set level 95"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+19\\.9569\\s+22\\.63769")
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+20\\.17683\\s+22\\.41776")
  expect_equal(manual_num(res, "CLEVEL"), 90)
})

test_that("level: R oracle reproduces mean confidence interval bounds", {
  auto <- as.data.frame(manual_auto_df())
  n <- nrow(auto)
  m <- mean(auto$mpg)
  se <- sd(auto$mpg) / sqrt(n)
  expect_equal(n, 74)
  expect_equal(round(m, 4), 21.2973)
  expect_equal(round(se, 7), 0.6725511)

  ci95 <- m + c(-1, 1) * qt(0.975, n - 1) * se
  ci90 <- m + c(-1, 1) * qt(0.95, n - 1) * se
  expect_equal(round(ci95, 5), c(19.95690, 22.63769))
  expect_equal(round(ci90, 5), c(20.17683, 22.41776))
})
