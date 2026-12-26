# Stata 19 Base Reference Manual — permute
# https://www.stata.com/manuals/rpermute.pdf
#
#   use "permute2.dta"
#   list, sepby(group)
#   ranksum y, by(group)
#   set seed 1234
#   permute group r(sum_obs), reps(10000) dots(100): ranksum y, by(group)

test_that("permute: manual example output", {
  res <- run_manual_example(
    c(
      "use \"permute2.dta\"",
      "list, sepby(group)",
      "ranksum y, by(group)",
      "set seed 1234",
      "permute group r(sum_obs), reps(10000) dots(100): ranksum y, by(group)"
    )
    , data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Combined\\s+17\\s+153\\s+153")
  # Approx: Monte Carlo permutation counts differ slightly due to RNG stream.
  expect_manual_row_approx(res, "^\\s*_pm_1\\s+79\\s+lower\\s+", c(223, 10000, 0.0223, 0.0015, 0.0195, 0.0254), rel_tol = 0.15, tol = 0.01, label = "perm lower")
  expect_manual_row_approx(res, "^\\s*upper\\s+", c(9817, 10000, 0.9817, 0.0013, 0.9789, 0.9842), rel_tol = 0.05, tol = 0.01, label = "perm upper")
})

