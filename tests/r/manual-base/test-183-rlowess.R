# Stata 19 Base Reference Manual — lowess
# https://www.stata.com/manuals/rlowess.pdf
#
# Example 1:
#   use "lowess1.dta", clear
#   lowess h1 depth
#   lowess h1 depth, bwidth(.4)
#
# Example 2:
#   use "auto.dta", clear
#   lowess foreign mpg, ylabel(0 "Domestic" 1 "Foreign") jitter(5) adjust
#   lowess foreign mpg, logit yline(0)

test_that("lowess: example 1 default and bwidth(.4)", {
  res <- run_manual_example(
    c(
      'use "lowess1.dta", clear',
      "lowess h1 depth, saving(default.gph, replace)",
      "graph export default.svg, replace",
      "lowess h1 depth, bwidth(.4) saving(bw40.gph, replace)",
      "graph export bw40.svg, replace"
    ),
    data = c("lowess1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "bandwidth = \\.8")
  expect_manual_output_match(res, "bandwidth = \\.4")
  expect_manual_plot_saved(res, "default.svg")
  expect_manual_plot_saved(res, "bw40.svg")

  if (file.exists(file.path(res$workdir, "default.svg"))) {
    svg_def <- paste(readLines(file.path(res$workdir, "default.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Lowess smoother", svg_def, fixed = TRUE), info = "default.svg missing title 'Lowess smoother'")
    expect_true(grepl("bandwidth = .8", svg_def, fixed = TRUE), info = "default.svg missing note 'bandwidth = .8'")
    expect_true(grepl("Wet hole 1", svg_def, fixed = TRUE), info = "default.svg missing ytitle 'Wet hole 1'")
    expect_true(grepl("Depth", svg_def, fixed = TRUE), info = "default.svg missing xtitle 'Depth'")
  }

  if (file.exists(file.path(res$workdir, "bw40.svg"))) {
    svg_bw40 <- paste(readLines(file.path(res$workdir, "bw40.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Lowess smoother", svg_bw40, fixed = TRUE), info = "bw40.svg missing title 'Lowess smoother'")
    expect_true(grepl("bandwidth = .4", svg_bw40, fixed = TRUE), info = "bw40.svg missing note 'bandwidth = .4'")
  }
})

test_that("lowess: example 1 bare manual commands", {
  res <- run_manual_example(
    c(
      'use "lowess1.dta", clear',
      "lowess h1 depth",
      "graph export bare_default.svg, replace",
      "lowess h1 depth, bwidth(.4)",
      "graph export bare_bw40.svg, replace"
    ),
    data = c("lowess1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "bare_default.svg")
  expect_manual_plot_saved(res, "bare_bw40.svg")
})

test_that("lowess: example 2 binary outcome adjust and logit", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      'lowess foreign mpg, ylabel(0 "Domestic" 1 "Foreign") jitter(5) adjust',
      "graph export foreign_adjust.svg, replace",
      "lowess foreign mpg, logit yline(0)",
      "graph export foreign_logit.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "foreign_adjust.svg")
  expect_manual_plot_saved(res, "foreign_logit.svg")

  if (file.exists(file.path(res$workdir, "foreign_adjust.svg"))) {
    svg_adj <- paste(readLines(file.path(res$workdir, "foreign_adjust.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Lowess smoother", svg_adj, fixed = TRUE), info = "foreign_adjust.svg missing 'Lowess smoother'")
    expect_true(grepl("Mean adjusted smooth", svg_adj, fixed = TRUE), info = "foreign_adjust.svg missing 'Mean adjusted smooth'")
    expect_true(grepl("Domestic", svg_adj, fixed = TRUE), info = "foreign_adjust.svg missing ylabel 'Domestic'")
    expect_true(grepl("Foreign", svg_adj, fixed = TRUE), info = "foreign_adjust.svg missing ylabel 'Foreign'")
    expect_true(grepl("bandwidth = .8", svg_adj, fixed = TRUE), info = "foreign_adjust.svg missing 'bandwidth = .8'")
  }

  if (file.exists(file.path(res$workdir, "foreign_logit.svg"))) {
    svg_log <- paste(readLines(file.path(res$workdir, "foreign_logit.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Lowess smoother", svg_log, fixed = TRUE), info = "foreign_logit.svg missing 'Lowess smoother'")
    expect_true(grepl("Logit transformed smooth", svg_log, fixed = TRUE), info = "foreign_logit.svg missing 'Logit transformed smooth'")
    expect_true(grepl("bandwidth = .8", svg_log, fixed = TRUE), info = "foreign_logit.svg missing 'bandwidth = .8'")
  }
})

test_that("lowess: generate(), adjust, mean, noweight, logit options", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "lowess foreign mpg, generate(sm_def) nograph",
      "lowess foreign mpg, adjust generate(sm_adj) nograph",
      "lowess foreign mpg, logit generate(sm_logit) nograph",
      "lowess foreign mpg, mean generate(sm_mean) nograph",
      "lowess foreign mpg, noweight generate(sm_nowt) nograph",
      "lowess foreign mpg, mean noweight generate(sm_mnw) nograph",
      "quietly summarize foreign",
      'display "MEAN_Y=" %12.8f r(mean)',
      "quietly summarize sm_adj",
      'display "MEAN_ADJ=" %12.8f r(mean)',
      'display "N_ADJ=" r(N)',
      "quietly summarize sm_def",
      'display "N_DEF=" r(N)',
      "quietly summarize sm_logit",
      'display "N_LOGIT=" r(N)',
      'display "MIN_LOGIT=" %12.6f r(min)',
      'display "MAX_LOGIT=" %12.6f r(max)',
      "quietly summarize sm_mean",
      'display "N_MEAN=" r(N)',
      "quietly summarize sm_nowt",
      'display "N_NOWT=" r(N)',
      "quietly summarize sm_mnw",
      'display "N_MNW=" r(N)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N_DEF"), 74)
  expect_equal(manual_num(res, "N_ADJ"), 74)
  expect_equal(manual_num(res, "N_LOGIT"), 74)
  expect_equal(manual_num(res, "N_MEAN"), 74)
  expect_equal(manual_num(res, "N_NOWT"), 74)
  expect_equal(manual_num(res, "N_MNW"), 74)
  # Per [R] lowess, adjust multiplies smoothed values so mean(sm_adj) == mean(foreign).
  expect_equal(manual_num(res, "MEAN_ADJ"), manual_num(res, "MEAN_Y"), tolerance = 1e-6)
  # Logit-transformed values span negative and positive log-odds around 0.
  expect_lt(manual_num(res, "MIN_LOGIT"), 0)
  expect_gt(manual_num(res, "MAX_LOGIT"), 0)
})
