# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtline
# https://www.stata.com/manuals/xtxtline.pdf
#
# Worked example in `Remarks and examples` (dataset: `xtline1.dta`):
#   - Example 1a: `xtset person day` and `xtline calories, tlabel(#3)` (by panel)
#   - Example 1b: `xtline calories, overlay` (overlaid panels)

test_that("xtline: Example 1 by-panel and overlaid line plots on xtline1", {
  code <- c(
    'use "xtline1.dta", clear',
    'display "XTSET_START"',
    "xtset person day",
    'display "XTSET_END"',
    'display "PVAR=" r(panelvar)',
    'display "TVAR=" r(timevar)',
    'display "BAL=" r(balanced)',
    'display "TDELTA=" r(tdelta)',
    'display "UNIT=" r(unit)',
    "xtline calories, tlabel(#3)",
    'graph export "xtline_by_panel.svg", replace',
    "xtline calories, overlay",
    'graph export "xtline_overlay.svg", replace'
  )

  res <- run_manual_example(code, data = "xtline1")
  expect_identical(res$status, 0L, info = res$output)

  sec_xt <- manual_section(res, "XTSET_START", "XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+person\\s+\\(strongly balanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+day,\\s+01jan2002\\s+to\\s+31dec2002")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+day")

  expect_identical(manual_tag(res, "PVAR"), "person")
  expect_identical(manual_tag(res, "TVAR"), "day")
  expect_identical(manual_tag(res, "BAL"), "strongly balanced")
  expect_manual_num_approx(res, "TDELTA", 1, tol = 0)
  expect_identical(manual_tag(res, "UNIT"), "daily")

  expect_manual_plot_saved(res, "xtline_by_panel.svg")
  expect_manual_plot_saved(res, "xtline_overlay.svg")
  expect_manual_plots_distinct(res, c("xtline_by_panel.svg", "xtline_overlay.svg"))
})
