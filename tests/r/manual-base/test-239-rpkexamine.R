# Stata 19 Base Reference Manual — pkexamine
# https://www.stata.com/manuals/rpkexamine.pdf
#
#   use "auc.dta"
#   list, abbrev(14)
#   pkexamine time concentration, graph
#   pkexamine time concentration, fit(7)
#   pkexamine time concentration, fit(7) graph line

test_that("pkexamine: manual example output", {
  res <- run_manual_example(
    c(
      'use "auc.dta", clear',
      "list, abbrev(14)",
      "pkexamine time concentration, graph saving(pk.gph, replace)",
      "pkexamine time concentration, fit(7)",
      "pkexamine time concentration, fit(7) graph line saving(pk7.gph, replace)",
      "graph export pk.svg, replace"
    )
    , data = c("auc")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum concentration =\\s+4\\.7")
  expect_manual_output_match(res, "Half life =\\s+24\\.8503")
  expect_manual_output_match(res, "85\\.24\\s+142\\.603\\s+107\\.759\\s+142\\.603")
  expect_manual_output_match(res, "Elimination rate =\\s+0\\.0349")
  expect_manual_output_match(res, "Half life =\\s+19\\.8354")
  expect_manual_output_match(res, "85\\.24\\s+131\\.027\\s+96\\.805\\s+129\\.181")
  expect_manual_output_match(res, "Fit based on last 7 points\\.")
  expect_manual_plot_saved(res, "pk.svg")
})

