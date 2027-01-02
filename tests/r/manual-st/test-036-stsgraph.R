# Stata 19 Survival Analysis Reference Manual — sts graph
# https://www.stata.com/manuals/ststsgraph.pdf
#
# Worked examples:
# - Including number lost on the graph (drug2.dta, drug2b.dta, drug2c.dta)
# - Graphing Nelson-Aalen cumulative hazard function (drug2.dta)
# - Graphing smoothed hazard function (default & gaussian kernel) (drug2.dta)
# - Adding classic and alternative at-risk tables (drug2.dta)

test_that("ST manual 036 sts graph: number lost, enter, and thrashing (drug2, drug2b, drug2c)", {
  res <- run_manual_example(
    c(
      'use "drug2.dta", clear',
      'sts graph, by(drug) lost',
      'graph export "drug2_by_lost.svg", replace',
      'use "drug2b.dta", clear',
      'sts graph, by(drug) lost',
      'graph export "drug2b_by_lost.svg", replace',
      'sts graph, by(drug) lost enter',
      'graph export "drug2b_by_lost_enter.svg", replace',
      'use "drug2c.dta", clear',
      'sts graph, by(drug) lost',
      'graph export "drug2c_by_lost.svg", replace',
      'sts graph, by(drug) lost enter',
      'graph export "drug2c_by_lost_enter.svg", replace'
    ),
    data = c("drug2", "drug2b", "drug2c")
  )

  expect_identical(res$status, 0L, info = res$output)

  plots <- c(
    "drug2_by_lost.svg",
    "drug2b_by_lost.svg",
    "drug2b_by_lost_enter.svg",
    "drug2c_by_lost.svg",
    "drug2c_by_lost_enter.svg"
  )
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("ST manual 036 sts graph: cumhaz, hazard, risktable, and altrisktable (drug2.dta)", {
  res <- run_manual_example(
    c(
      'use "drug2.dta", clear',
      'stset, noshow',
      'sts graph, cumhaz by(drug)',
      'graph export "ch_by.svg", replace',
      'sts graph, cumhaz by(drug) lost',
      'graph export "ch_by_lost.svg", replace',
      'sts graph, hazard by(drug)',
      'graph export "h_by.svg", replace',
      'sts graph, hazard by(drug) kernel(gauss) width(5 7) title(Comparison of hazard functions)',
      'graph export "h_by_gauss.svg", replace',
      'sts graph, by(drug) risktable',
      'graph export "rt_default.svg", replace',
      'sts graph, by(drug) risktable legend(ring(0) position(2) rows(2) region(lcolor(black)))',
      'graph export "rt_legend.svg", replace',
      'sts graph, by(drug) risktable(, order(1 "Placebo" 2 "Test drug"))',
      'graph export "rt_order.svg", replace',
      'sts graph, by(drug) risktable(, order(1 "Placebo" 2 "Test drug") rowtitle(, justification(left)))',
      'graph export "rt_left.svg", replace',
      'sts graph, by(drug) risktable(, order(1 "Placebo" 2 "Test drug") rowtitle(, justification(left)) title(, at(rowtitle)))',
      'graph export "rt_title_align.svg", replace',
      'sts graph, by(drug) altrisktable',
      'graph export "art_default.svg", replace',
      'sts graph, by(drug) altrisktable(, show(atrisk cumlost) grouptitle("Placebo") group(#1)) altrisktable(, grouptitle("Test drug") group(#2) rowtitle("AT RISK") row(1))',
      'graph export "art_custom.svg", replace'
    ),
    data = "drug2"
  )

  expect_identical(res$status, 0L, info = res$output)

  plots <- c(
    "ch_by.svg",
    "ch_by_lost.svg",
    "h_by.svg",
    "h_by_gauss.svg",
    "rt_default.svg",
    "rt_legend.svg",
    "rt_order.svg",
    "rt_left.svg",
    "rt_title_align.svg",
    "art_default.svg",
    "art_custom.svg"
  )
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)

  # Classic risktable values printed in manual at times 0, 10, 20, 30, 40:
  # drug = 0: 20, 8, 2, 0, 0
  # drug = 1: 28, 23, 14, 6, 0
  rt_txt <- paste(readLines(file.path(res$workdir, "rt_default.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("Number at risk", rt_txt), info = "Expected 'Number at risk' in rt_default.svg")
  expect_true(grepl("20", rt_txt) && grepl("28", rt_txt), info = "Expected initial counts 20 and 28 in rt_default.svg")

  # Alternative risktable values printed in manual:
  art_txt <- paste(readLines(file.path(res$workdir, "art_default.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("At-risk table", art_txt), info = "Expected 'At-risk table' in art_default.svg")
  expect_true(grepl("Cum\\. lost", art_txt) && grepl("Cum\\. fail", art_txt), info = "Expected Cum. lost/fail in art_default.svg")
})
