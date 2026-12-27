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

pk_svg_count <- function(svg, tag) {
  m <- gregexpr(paste0("<", tag, "\\b"), svg, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1L] == -1L) 0L else length(m)
}

pk_svg_paths <- function(svg) {
  m <- gregexpr('<path[^>]*\\sd="([^"]+)"', svg, perl = TRUE)
  hits <- regmatches(svg, m)[[1]]
  sub('.*\\sd="([^"]+)".*', "\\1", hits, perl = TRUE)
}

pk_svg_path_xs <- function(path_d) {
  m <- gregexpr("[ML]\\s*(-?\\d+(?:\\.\\d+)?)\\s+(-?\\d+(?:\\.\\d+)?)", path_d, perl = TRUE)
  hits <- regmatches(path_d, m)[[1]]
  if (length(hits) == 0L) return(numeric())
  as.numeric(sub("^[ML]\\s*(-?\\d+(?:\\.\\d+)?).*", "\\1", hits, perl = TRUE))
}

test_that("pkexamine: exact manual graph invocations and SVG structure (pp. 4-5)", {
  res <- run_manual_example(
    c(
      'use "auc.dta", clear',
      "list, abbrev(14)",
      "pkexamine time concentration, graph",
      "graph export pk_default.svg, replace",
      "pkexamine time concentration, fit(7)",
      "pkexamine time concentration, fit(7) graph line",
      "graph export pk_fit7_line.svg, replace"
    ),
    data = c("auc")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  if (!identical(res$status, 0L)) {
    return(invisible())
  }

  # Exact manual tables for default fit(3) (p. 4) and fit(7) (pp. 4-5).
  expect_manual_output_match(res, "Maximum concentration =\\s+4\\.7")
  expect_manual_output_match(res, "Time of maximum concentration =\\s+3")
  expect_manual_output_match(res, "Time of last observation \\(Tmax\\) =\\s+32")
  expect_manual_output_match(res, "Elimination rate =\\s+0\\.0279")
  expect_manual_output_match(res, "Half life =\\s+24\\.8503")
  expect_manual_output_match(res, "85\\.24\\s+142\\.603\\s+107\\.759\\s+142\\.603")
  expect_manual_output_match(res, "Fit based on last 3 points\\.")
  expect_manual_output_match(res, "Elimination rate =\\s+0\\.0349")
  expect_manual_output_match(res, "Half life =\\s+19\\.8354")
  expect_manual_output_match(res, "85\\.24\\s+131\\.027\\s+96\\.805\\s+129\\.181")
  expect_manual_output_match(res, "Fit based on last 7 points\\.")

  # Graph 1: pkexamine time concentration, graph (p. 4).
  expect_manual_plot_saved(res, "pk_default.svg")
  p1 <- file.path(res$workdir, "pk_default.svg")
  if (file.exists(p1)) {
    svg1 <- paste(readLines(p1, warn = FALSE), collapse = "\n")
    expect_true(pk_svg_count(svg1, "svg") >= 1L, info = "pk_default.svg missing <svg> root")
    expect_true(pk_svg_count(svg1, "line") >= 2L, info = "pk_default.svg missing axis <line> elements")
    paths1 <- pk_svg_paths(svg1)
    expect_gte(length(paths1), 1L, label = "pk_default.svg missing concentration-time curve <path>")
    if (length(paths1) >= 1L) {
      expect_true(grepl("^M ", paths1[[1]]), info = "pk_default.svg curve path should start with M")
      expect_gte(length(pk_svg_path_xs(paths1[[1]])), 13L,
                 label = "pk_default.svg curve should connect all 13 auc.dta observations")
    }
    expect_true(pk_svg_count(svg1, "circle") >= 13L,
                info = "pk_default.svg missing marker <circle> elements for 13 observations")
    expect_true(grepl("Concentration", svg1, fixed = TRUE),
                info = "pk_default.svg missing y-axis label 'Concentration'")
    expect_true(grepl("Time", svg1, fixed = TRUE),
                info = "pk_default.svg missing x-axis label 'Time'")
    for (tick in c("0", "1", "2", "3", "4", "5", "10", "20", "30")) {
      expect_true(grepl(paste0(">", tick, "<"), svg1, fixed = TRUE),
                  info = paste("pk_default.svg missing manual axis tick", tick))
    }
  }

  # Graph 2: pkexamine time concentration, fit(7) graph line (p. 5).
  expect_manual_plot_saved(res, "pk_fit7_line.svg")
  p2 <- file.path(res$workdir, "pk_fit7_line.svg")
  if (file.exists(p2)) {
    svg2 <- paste(readLines(p2, warn = FALSE), collapse = "\n")
    expect_true(pk_svg_count(svg2, "svg") >= 1L, info = "pk_fit7_line.svg missing <svg> root")
    expect_true(pk_svg_count(svg2, "line") >= 2L, info = "pk_fit7_line.svg missing axis <line> elements")
    paths2 <- pk_svg_paths(svg2)
    expect_gte(length(paths2), 2L,
               label = "pk_fit7_line.svg should contain concentration-time curve plus linear extension")
    if (length(paths2) >= 2L) {
      expect_true(all(grepl("^M ", paths2[1:2])), info = "pk_fit7_line.svg paths should start with M")
      xs_curve <- pk_svg_path_xs(paths2[[1]])
      xs_ext <- pk_svg_path_xs(paths2[[2]])
      expect_gte(length(xs_curve), 13L,
                 label = "pk_fit7_line.svg observed curve should have 13 points")
      expect_gte(length(xs_ext), 2L,
                 label = "pk_fit7_line.svg linear extension path should have at least 2 points")
      if (length(xs_curve) > 0L && length(xs_ext) > 0L) {
        expect_gt(max(xs_ext), max(xs_curve),
                  label = "pk_fit7_line.svg linear extension must extend past Tmax")
      }
    }
    expect_true(pk_svg_count(svg2, "circle") >= 13L,
                info = "pk_fit7_line.svg missing marker <circle> elements for 13 observations")
    expect_true(grepl("Concentration", svg2, fixed = TRUE),
                info = "pk_fit7_line.svg missing y-axis label 'Concentration'")
    expect_true(grepl("Time", svg2, fixed = TRUE),
                info = "pk_fit7_line.svg missing x-axis label 'Time'")
    for (tick in c("0", "1", "2", "3", "4", "5", "10", "20", "30", "40", "50")) {
      expect_true(grepl(paste0(">", tick, "<"), svg2, fixed = TRUE),
                  info = paste("pk_fit7_line.svg missing manual axis tick", tick))
    }
  }
})

