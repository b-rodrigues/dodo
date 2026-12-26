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
  expect_manual_output_match(res, "_pm_1\\s+79\\s+lower\\s+223\\s+10000\\s+\\.0223\\s+\\.0015\\s+\\.0195\\s+\\.0254")
  expect_manual_output_match(res, "upper\\s+9817\\s+10000\\s+\\.9817\\s+\\.0013\\s+\\.9789\\s+\\.9842")
})

