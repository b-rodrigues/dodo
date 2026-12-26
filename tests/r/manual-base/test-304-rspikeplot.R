# Stata 19 Base Reference Manual — spikeplot
# https://www.stata.com/manuals/rspikeplot.pdf
#
# Example 1: ghanaage.dta
#   use "ghanaage.dta"
#   spikeplot age [fw=pop], ytitle("Population in 1,000s") xlab(0(10)90) xmtick(5(10)85)
#
# Example 2: simulated N(0,1), round(.10), and rootogram
#   clear
#   set seed 1234567
#   set obs 5000
#   generate normal = rnormal()
#   label variable normal "Gaussian(0,1) random numbers"
#   spikeplot normal, round(.10) xlab(-4(1)4)
#   spikeplot normal, round(.10) xlab(-4(1)4) root
#
# Example 3: time-series daily rainfall with [fw=rain] if rain and base()
#   spikeplot day [fw=rain] if rain, ytitle("Daily rainfall in mm")
#
# Options: fraction, root/fraction mutual exclusion.

read_manual_svg <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  if (!file.exists(path)) return(NA_character_)
  paste(readLines(path, warn = FALSE), collapse = "\n")
}

count_svg_spikes <- function(svg) {
  if (is.na(svg)) return(0L)
  # Spikes may be drawn as thin <rect> bars (excluding background/frame rects),
  # or as vertical <line> / <path> elements.
  rect_m <- regmatches(svg, gregexpr("<rect\\b[^>]*>", svg, perl = TRUE))[[1]]
  data_rects <- sum(!grepl('width="100%"|fill="#ffffff"', rect_m, perl = TRUE))
  line_m <- regmatches(svg, gregexpr("<line\\b[^>]*>", svg, perl = TRUE))[[1]]
  # Exclude horizontal grid lines and axis tick stubs by checking vertical lines spanning plot height > 5px
  vert_lines <- 0L
  for (ln in line_m) {
    x1 <- suppressWarnings(as.numeric(sub('.*x1="([^"]+)".*', "\\1", ln)))
    x2 <- suppressWarnings(as.numeric(sub('.*x2="([^"]+)".*', "\\1", ln)))
    y1 <- suppressWarnings(as.numeric(sub('.*y1="([^"]+)".*', "\\1", ln)))
    y2 <- suppressWarnings(as.numeric(sub('.*y2="([^"]+)".*', "\\1", ln)))
    if (is.finite(x1) && is.finite(x2) && is.finite(y1) && is.finite(y2) &&
        abs(x1 - x2) < 0.5 && abs(y1 - y2) > 5) {
      vert_lines <- vert_lines + 1L
    }
  }
  path_m <- gregexpr("<path\\b", svg, perl = TRUE)[[1]]
  n_paths <- if (length(path_m) == 1L && path_m[1L] == -1L) 0L else length(path_m)
  as.integer(data_rects + vert_lines + n_paths)
}

expect_svg_text <- function(svg, text, label = text, fixed = TRUE) {
  expect_true(
    !is.na(svg) && grepl(text, svg, fixed = fixed),
    info = paste0("SVG missing expected text [", label, "]: ", text)
  )
}

test_that("spikeplot: Example 1 (ghanaage.dta) SVG structure, spikes, titles, and axes", {
  res <- run_manual_example(
    c(
      'use "ghanaage.dta", clear',
      'spikeplot age [fw=pop], ytitle("Population in 1,000s") xlab(0(10)90) xmtick(5(10)85)',
      "graph export spikeplot_ex1.svg, replace"
    ),
    data = c("ghanaage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "spikeplot_ex1.svg")

  svg <- read_manual_svg(res, "spikeplot_ex1.svg")
  expect_true(!is.na(svg) && grepl("<svg\\b", svg) && grepl("</svg>", svg))
  # 91 integer ages (0..90) should produce many vertical spike elements (lines or paths)
  expect_gte(count_svg_spikes(svg), 91L)
  expect_svg_text(svg, "Population in 1,000s", "ytitle")
  expect_svg_text(svg, "Age in years", "xtitle from var label")
  for (xt in seq(0, 90, by = 10)) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", xt), svg, perl = TRUE),
      info = paste("Missing x-axis tick label:", xt)
    )
  }
  for (yt in c(0, 100, 200, 300)) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", yt), svg, perl = TRUE),
      info = paste("Missing y-axis tick label:", yt)
    )
  }
})

test_that("spikeplot: Example 2 frequency and rootogram with round(.10)", {
  res <- run_manual_example(
    c(
      "clear",
      "set seed 1234567",
      "set obs 5000",
      "generate normal = rnormal()",
      'label variable normal "Gaussian(0,1) random numbers"',
      "spikeplot normal, round(.10) xlab(-4(1)4)",
      "graph export spikeplot_ex2_freq.svg, replace",
      "spikeplot normal, round(.10) xlab(-4(1)4) root",
      "graph export spikeplot_ex2_root.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "spikeplot_ex2_freq.svg")
  expect_manual_plot_saved(res, "spikeplot_ex2_root.svg")

  svg_freq <- read_manual_svg(res, "spikeplot_ex2_freq.svg")
  expect_true(!is.na(svg_freq) && grepl("<svg\\b", svg_freq) && grepl("</svg>", svg_freq))
  expect_gte(count_svg_spikes(svg_freq), 50L)
  expect_svg_text(svg_freq, "Frequency", "default freq ytitle")
  expect_svg_text(svg_freq, "Gaussian(0,1) random numbers", "xtitle from var label")
  for (xt in -4:4) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", xt), svg_freq, perl = TRUE),
      info = paste("freq SVG missing x-axis tick label:", xt)
    )
  }
  for (yt in c(0, 100, 200)) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", yt), svg_freq, perl = TRUE),
      info = paste("freq SVG missing y-axis tick label:", yt)
    )
  }

  svg_root <- read_manual_svg(res, "spikeplot_ex2_root.svg")
  expect_true(!is.na(svg_root) && grepl("<svg\\b", svg_root) && grepl("</svg>", svg_root))
  expect_gte(count_svg_spikes(svg_root), 50L)
  expect_svg_text(svg_root, "Root of frequency", "root ytitle")
  expect_svg_text(svg_root, "Gaussian(0,1) random numbers", "root xtitle from var label")
  for (xt in -4:4) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", xt), svg_root, perl = TRUE),
      info = paste("root SVG missing x-axis tick label:", xt)
    )
  }
  for (yt in c(0, 5, 10, 15)) {
    expect_true(
      grepl(sprintf(">\\s*%d\\s*</text>", yt), svg_root, perl = TRUE),
      info = paste("root SVG missing y-axis tick label:", yt)
    )
  }
})

test_that("spikeplot: fraction option and root/fraction conflict", {
  res <- run_manual_example(
    c(
      "clear",
      "input x",
      "1",
      "1",
      "2",
      "3",
      "end",
      "spikeplot x, fraction",
      "graph export spikeplot_frac.svg, replace",
      "capture noisily spikeplot x, root fraction",
      'display "RC_BOTH=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "spikeplot_frac.svg")
  svg_frac <- read_manual_svg(res, "spikeplot_frac.svg")
  expect_true(!is.na(svg_frac) && grepl("<svg\\b", svg_frac) && grepl("</svg>", svg_frac))
  expect_gte(count_svg_spikes(svg_frac), 3L)
  expect_svg_text(svg_frac, "Fraction", "fraction ytitle")
  expect_true(grepl("\\.5|0\\.5", svg_frac, perl = TRUE), info = "fraction SVG missing 0.5 y-axis scale")

  expect_true(manual_num(res, "RC_BOTH") != 0, info = res$output)
})

test_that("spikeplot: Example 3 time-series rainfall with if qualifier and base()", {
  res <- run_manual_example(
    c(
      "clear",
      "input day rain",
      "1 0",
      "2 5",
      "3 12",
      "4 0",
      "5 8",
      "6 20",
      "7 3",
      "end",
      'spikeplot day [fw=rain] if rain, ytitle("Daily rainfall in mm")',
      "graph export spikeplot_ex3.svg, replace",
      'spikeplot day [fw=rain] if rain, base(5) ytitle("Daily rainfall in mm")',
      "graph export spikeplot_ex3_base.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "spikeplot_ex3.svg")
  expect_manual_plot_saved(res, "spikeplot_ex3_base.svg")

  svg <- read_manual_svg(res, "spikeplot_ex3.svg")
  expect_true(!is.na(svg) && grepl("<svg\\b", svg) && grepl("</svg>", svg))
  expect_gte(count_svg_spikes(svg), 5L)
  expect_svg_text(svg, "Daily rainfall in mm", "ytitle")
  expect_svg_text(svg, "day", "xtitle")

  svg_base <- read_manual_svg(res, "spikeplot_ex3_base.svg")
  expect_true(!is.na(svg_base) && grepl("<svg\\b", svg_base) && grepl("</svg>", svg_base))
  expect_gte(count_svg_spikes(svg_base), 5L)
  expect_svg_text(svg_base, "Daily rainfall in mm", "base() ytitle")
})
