# Stata 19 Base Reference Manual — qc (cchart, pchart, rchart, xchart, shewhart)
# https://www.stata.com/manuals/rqc.pdf
#
# Example 1: cchart (ncu.dta)
# Example 2: pchart (ncu2.dta fixed ssize, ncu3.dta unequal ssize + stabilize + generate)
# Example 3: rchart (5x5 m1-m5, default and std(.3))
# Example 4: xchart (5x5 m1-m5, default, mean(11), mean(11) std(.3), lower/upper)
# Example 5: shewhart (5x5 m1-m5, connect(l) mean(11) std(.4))
# Stored results: all r() scalars for each command.

read_qc_svg <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  if (!file.exists(path)) return(NA_character_)
  paste(readLines(path, warn = FALSE), collapse = "\n")
}

count_svg_geom <- function(svg) {
  if (is.na(svg)) return(0L)
  m <- gregexpr("<(line|path|circle|rect|polyline)\\b", svg, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1L] == -1L) 0L else length(m)
}

expect_svg_text <- function(svg, text, label = text, fixed = TRUE) {
  expect_true(
    !is.na(svg) && grepl(text, svg, fixed = fixed),
    info = paste0("SVG missing expected text [", label, "]: ", text)
  )
}

qc_m1_m5_input <- c(
  "clear",
  "input m1 m2 m3 m4 m5",
  "10 11 10 11 12",
  "12 10 9 10 9",
  "10 11 10 12 10",
  "9 9 9 10 11",
  "12 12 12 12 13",
  "end"
)

test_that("qc Example 1: cchart output, r() stored results, nograph, and SVG", {
  res <- run_manual_example(
    c(
      'use "ncu.dta", clear',
      "describe",
      "list in 1/5",
      "cchart defects day, title(c chart for nonconforming transistors) saving(cchart.gph, replace)",
      'display "C_CBAR=" r(cbar)',
      'display "C_LCL=" r(lcl_c)',
      'display "C_UCL=" r(ucl_c)',
      'display "C_N=" r(N)',
      'display "C_OUT=" r(out_c)',
      'display "C_BELOW=" r(below_c)',
      'display "C_ABOVE=" r(above_c)',
      "graph export cchart.svg, replace",
      "cchart defects day, nograph",
      'display "CNG_CBAR=" r(cbar)',
      'display "CNG_N=" r(N)'
    ),
    data = c("ncu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+7")
  expect_manual_output_match(res, "5\\.\\s+5\\s+9")
  expect_manual_output_match(res, "20\\.36729")
  expect_manual_output_match(res, "10\\.6")
  expect_manual_output_match(res, "\\.8327076")
  expect_manual_output_match(res, "0 units are out of control\\.")

  # Stored results r()
  expect_equal(manual_num(res, "C_CBAR"), 10.6, tolerance = 1e-6)
  expect_equal(manual_num(res, "C_LCL"), 10.6 - 3 * sqrt(10.6), tolerance = 1e-5)
  expect_equal(manual_num(res, "C_UCL"), 10.6 + 3 * sqrt(10.6), tolerance = 1e-5)
  expect_equal(manual_num(res, "C_N"), 30)
  expect_equal(manual_num(res, "C_OUT"), 0)
  expect_equal(manual_num(res, "C_BELOW"), 0)
  expect_equal(manual_num(res, "C_ABOVE"), 0)
  expect_equal(manual_num(res, "CNG_CBAR"), 10.6, tolerance = 1e-6)
  expect_equal(manual_num(res, "CNG_N"), 30)

  # SVG content checks
  expect_manual_plot_saved(res, "cchart.svg")
  svg <- read_qc_svg(res, "cchart.svg")
  expect_true(!is.na(svg) && grepl("<svg\\b", svg) && grepl("</svg>", svg))
  expect_gte(count_svg_geom(svg), 10L)
  expect_svg_text(svg, "c chart for nonconforming transistors", "title")
  expect_svg_text(svg, "Number of nonconforming units", "ytitle")
  expect_svg_text(svg, "Day in April", "xtitle")
  expect_svg_text(svg, "0 units are out of control.", "note")
  expect_svg_text(svg, "10.6", "center line label")
  expect_svg_text(svg, "20.36729", "UCL label")
  expect_svg_text(svg, ".8327076", "LCL label")
  for (xt in c(0, 10, 20, 30)) {
    expect_true(grepl(sprintf(">\\s*%d\\s*</text>", xt), svg, perl = TRUE), info = paste("cchart SVG missing x tick:", xt))
  }
})

test_that("qc Example 2a: pchart (ncu2.dta, fixed sample size)", {
  res <- run_manual_example(
    c(
      'use "ncu2.dta", clear',
      "describe",
      "list in 1/5",
      "pchart rejects day ssize",
      'display "P2_PBAR=" r(pbar)',
      'display "P2_LCL=" r(lcl_p)',
      'display "P2_UCL=" r(ucl_p)',
      'display "P2_N=" r(N)',
      'display "P2_OUT=" r(out_p)',
      'display "P2_BELOW=" r(below_p)',
      'display "P2_ABOVE=" r(above_p)',
      "graph export pchart_ncu2.svg, replace"
    ),
    data = c("ncu2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+7\\s+1000")
  expect_manual_output_match(res, "5\\.\\s+5\\s+9\\s+1000")
  expect_manual_output_match(res, "0 units are out of control\\.")

  pbar <- 0.0106
  se <- sqrt(pbar * (1 - pbar) / 1000)
  expect_equal(manual_num(res, "P2_PBAR"), pbar, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_LCL"), pbar - 3 * se, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_UCL"), pbar + 3 * se, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_N"), 30)
  expect_equal(manual_num(res, "P2_OUT"), 0)
  expect_equal(manual_num(res, "P2_BELOW"), 0)
  expect_equal(manual_num(res, "P2_ABOVE"), 0)

  expect_manual_plot_saved(res, "pchart_ncu2.svg")
  svg <- read_qc_svg(res, "pchart_ncu2.svg")
  expect_true(!is.na(svg) && grepl("<svg\\b", svg) && grepl("</svg>", svg))
  expect_gte(count_svg_geom(svg), 10L)
  expect_svg_text(svg, "Fraction defective", "ytitle")
  expect_svg_text(svg, "Day in April", "xtitle")
  expect_svg_text(svg, "0 units are out of control.", "note")
  expect_svg_text(svg, ".0106", "pbar label")
  expect_svg_text(svg, ".0203154", "UCL label")
  expect_svg_text(svg, ".0008846", "LCL label")
})

test_that("qc Example 2b: pchart (ncu3.dta, unequal ssize, stabilize, generate)", {
  res <- run_manual_example(
    c(
      'use "ncu3.dta", clear',
      "list in 1/5",
      "pchart rejects day ssize, generate(p_frac p_lcl p_ucl)",
      'display "P3_PBAR=" r(pbar)',
      'display "P3_LCL=" r(lcl_p)',
      'display "P3_UCL=" r(ucl_p)',
      'display "P3_N=" r(N)',
      'display "P3_OUT=" r(out_p)',
      'display "P3_BELOW=" r(below_p)',
      'display "P3_ABOVE=" r(above_p)',
      "graph export pchart_ncu3.svg, replace",
      'save "ncu3_gen.dta", replace',
      "pchart rejects day ssize, stabilize",
      'display "P3S_PBAR=" r(pbar)',
      'display "P3S_N=" r(N)',
      'display "P3S_OUT=" r(out_p)',
      'display "P3S_BELOW=" r(below_p)',
      'display "P3S_ABOVE=" r(above_p)',
      "graph export pchart_ncu3_stab.svg, replace"
    ),
    data = c("ncu3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+7\\s+920")
  expect_manual_output_match(res, "5\\.\\s+5\\s+9\\s+950")
  expect_manual_output_match(res, "0 units are out of control\\.")

  # Expected pbar = mean(rejects / ssize) = 0.0119445037
  expect_equal(manual_num(res, "P3_PBAR"), 0.0119445037, tolerance = 1e-6)
  expect_equal(manual_num(res, "P3_N"), 30)
  expect_equal(manual_num(res, "P3_OUT"), 0)
  expect_equal(manual_num(res, "P3_BELOW"), 0)
  expect_equal(manual_num(res, "P3_ABOVE"), 0)

  # generate() stored variables check
  gen_path <- file.path(res$workdir, "ncu3_gen.dta")
  expect_true(file.exists(gen_path), info = res$output)
  if (file.exists(gen_path)) {
    df <- haven::read_dta(gen_path)
    expect_true(all(c("p_frac", "p_lcl", "p_ucl") %in% names(df)))
    ssize_n <- as.numeric(df$ssize)
    pbar <- mean(as.numeric(df$rejects) / ssize_n)
    expect_equal(as.numeric(df$p_frac), as.numeric(df$rejects) / ssize_n, tolerance = 1e-6)
    expect_equal(as.numeric(df$p_lcl), pbar - 3 * sqrt(pbar * (1 - pbar) / ssize_n), tolerance = 1e-6)
    expect_equal(as.numeric(df$p_ucl), pbar + 3 * sqrt(pbar * (1 - pbar) / ssize_n), tolerance = 1e-6)
  }

  expect_manual_plot_saved(res, "pchart_ncu3.svg")
  svg_u <- read_qc_svg(res, "pchart_ncu3.svg")
  expect_true(!is.na(svg_u) && grepl("<svg\\b", svg_u) && grepl("</svg>", svg_u))
  expect_gte(count_svg_geom(svg_u), 10L)
  expect_svg_text(svg_u, "Fraction defective", "ytitle")
  expect_svg_text(svg_u, "Days in April", "xtitle")
  expect_svg_text(svg_u, ".0119445", "pbar label")

  expect_equal(manual_num(res, "P3S_PBAR"), 0.0119445037, tolerance = 1e-6)
  expect_equal(manual_num(res, "P3S_N"), 30)
  expect_equal(manual_num(res, "P3S_OUT"), 0)
  expect_equal(manual_num(res, "P3S_BELOW"), 0)
  expect_equal(manual_num(res, "P3S_ABOVE"), 0)

  expect_manual_plot_saved(res, "pchart_ncu3_stab.svg")
  svg_s <- read_qc_svg(res, "pchart_ncu3_stab.svg")
  expect_true(!is.na(svg_s) && grepl("<svg\\b", svg_s) && grepl("</svg>", svg_s))
  expect_gte(count_svg_geom(svg_s), 10L)
  expect_svg_text(svg_s, "Fraction defective", "stabilized ytitle")
  expect_svg_text(svg_s, "Standard Deviation units", "stabilized ytitle line 2")
  expect_svg_text(svg_s, "Stabilized p Chart, average number of defects = .0119.", "stabilized note")
  expect_svg_text(svg_s, "0 units are out of control.", "stabilized out-of-control note")
})

test_that("qc Example 3: rchart (default and std(.3))", {
  res <- run_manual_example(
    c(
      qc_m1_m5_input,
      "rchart m1-m5, connect(l)",
      'display "R1_CL=" r(central_line)',
      'display "R1_LCL=" r(lcl_r)',
      'display "R1_UCL=" r(ucl_r)',
      'display "R1_N=" r(N)',
      'display "R1_OUT=" r(out_r)',
      'display "R1_BELOW=" r(below_r)',
      'display "R1_ABOVE=" r(above_r)',
      "graph export rchart1.svg, replace",
      "rchart m1-m5, connect(l) std(.3)",
      'display "R2_CL=" r(central_line)',
      'display "R2_LCL=" r(lcl_r)',
      'display "R2_UCL=" r(ucl_r)',
      'display "R2_N=" r(N)',
      'display "R2_OUT=" r(out_r)',
      'display "R2_BELOW=" r(below_r)',
      'display "R2_ABOVE=" r(above_r)',
      "graph export rchart2.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Default rchart (manual p. 10)
  expect_equal(manual_num(res, "R1_CL"), 2, tolerance = 1e-4)
  expect_equal(manual_num(res, "R1_LCL"), 0, tolerance = 1e-4)
  expect_equal(manual_num(res, "R1_UCL"), 4.23, tolerance = 1e-3)
  expect_equal(manual_num(res, "R1_N"), 5)
  expect_equal(manual_num(res, "R1_OUT"), 0)
  expect_equal(manual_num(res, "R1_BELOW"), 0)
  expect_equal(manual_num(res, "R1_ABOVE"), 0)

  expect_manual_plot_saved(res, "rchart1.svg")
  svg1 <- read_qc_svg(res, "rchart1.svg")
  expect_true(!is.na(svg1) && grepl("<svg\\b", svg1) && grepl("</svg>", svg1))
  expect_gte(count_svg_geom(svg1), 5L)
  expect_svg_text(svg1, "Range", "rchart1 ytitle")
  expect_svg_text(svg1, "Sample", "rchart1 xtitle")
  expect_svg_text(svg1, "4.23", "rchart1 UCL")
  expect_svg_text(svg1, "0 units are out of control.", "rchart1 note")

  # rchart with std(.3) (manual p. 10)
  expect_equal(manual_num(res, "R2_CL"), 0.6978, tolerance = 1e-4)
  expect_equal(manual_num(res, "R2_LCL"), -2.121525, tolerance = 1e-4)
  expect_equal(manual_num(res, "R2_UCL"), 2.721525, tolerance = 1e-4)
  expect_equal(manual_num(res, "R2_N"), 5)
  expect_equal(manual_num(res, "R2_OUT"), 1)
  expect_equal(manual_num(res, "R2_BELOW"), 0)
  expect_equal(manual_num(res, "R2_ABOVE"), 1)

  expect_manual_plot_saved(res, "rchart2.svg")
  svg2 <- read_qc_svg(res, "rchart2.svg")
  expect_true(!is.na(svg2) && grepl("<svg\\b", svg2) && grepl("</svg>", svg2))
  expect_gte(count_svg_geom(svg2), 5L)
  expect_svg_text(svg2, "Range", "rchart2 ytitle")
  expect_svg_text(svg2, "Sample", "rchart2 xtitle")
  expect_svg_text(svg2, "1 unit is out of control.", "rchart2 note")
})

test_that("qc Example 4: xchart (default, mean, mean+std, lower+upper)", {
  res <- run_manual_example(
    c(
      qc_m1_m5_input,
      "xchart m1-m5, connect(l)",
      'display "X1_XBAR=" r(xbar)',
      'display "X1_LCL=" r(lcl_x)',
      'display "X1_UCL=" r(ucl_x)',
      'display "X1_N=" r(N)',
      'display "X1_OUT=" r(out_x)',
      'display "X1_BELOW=" r(below_x)',
      'display "X1_ABOVE=" r(above_x)',
      "graph export xchart1.svg, replace",
      "xchart m1-m5, connect(l) mean(11)",
      'display "X2_XBAR=" r(xbar)',
      'display "X2_LCL=" r(lcl_x)',
      'display "X2_UCL=" r(ucl_x)',
      'display "X2_OUT=" r(out_x)',
      'display "X2_BELOW=" r(below_x)',
      'display "X2_ABOVE=" r(above_x)',
      "xchart m1-m5, connect(l) mean(11) std(.3)",
      'display "X3_XBAR=" r(xbar)',
      'display "X3_LCL=" r(lcl_x)',
      'display "X3_UCL=" r(ucl_x)',
      'display "X3_OUT=" r(out_x)',
      'display "X3_BELOW=" r(below_x)',
      'display "X3_ABOVE=" r(above_x)',
      "xchart m1-m5, connect(l) mean(11) lower(10) upper(12)",
      'display "X4_XBAR=" r(xbar)',
      'display "X4_LCL=" r(lcl_x)',
      'display "X4_UCL=" r(ucl_x)',
      'display "X4_OUT=" r(out_x)',
      'display "X4_BELOW=" r(below_x)',
      'display "X4_ABOVE=" r(above_x)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # 4a: default xchart (manual p. 11)
  expect_equal(manual_num(res, "X1_XBAR"), 10.64, tolerance = 1e-4)
  expect_equal(manual_num(res, "X1_LCL"), 9.486, tolerance = 1e-3)
  expect_equal(manual_num(res, "X1_UCL"), 11.794, tolerance = 1e-3)
  expect_equal(manual_num(res, "X1_N"), 5)
  expect_equal(manual_num(res, "X1_OUT"), 1)
  expect_equal(manual_num(res, "X1_BELOW"), 0)
  expect_equal(manual_num(res, "X1_ABOVE"), 1)

  expect_manual_plot_saved(res, "xchart1.svg")
  svg1 <- read_qc_svg(res, "xchart1.svg")
  expect_true(!is.na(svg1) && grepl("<svg\\b", svg1) && grepl("</svg>", svg1))
  expect_gte(count_svg_geom(svg1), 5L)
  expect_svg_text(svg1, "Average", "xchart1 ytitle")
  expect_svg_text(svg1, "Sample", "xchart1 xtitle")
  expect_svg_text(svg1, "11.794", "xchart1 UCL")
  expect_svg_text(svg1, "10.64", "xchart1 xbar")
  expect_svg_text(svg1, "9.486", "xchart1 LCL")
  expect_svg_text(svg1, "1 unit is out of control.", "xchart1 note")

  # 4b: mean(11)
  expect_equal(manual_num(res, "X2_XBAR"), 11, tolerance = 1e-6)
  expect_equal(manual_num(res, "X2_LCL"), 9.846, tolerance = 1e-3)
  expect_equal(manual_num(res, "X2_UCL"), 12.154, tolerance = 1e-3)
  expect_equal(manual_num(res, "X2_OUT"), 2)
  expect_equal(manual_num(res, "X2_BELOW"), 1)
  expect_equal(manual_num(res, "X2_ABOVE"), 1)

  # 4c: mean(11) std(.3)
  expect_equal(manual_num(res, "X3_XBAR"), 11, tolerance = 1e-6)
  expect_equal(manual_num(res, "X3_LCL"), 11 - 3 * 0.3 / sqrt(5), tolerance = 1e-5)
  expect_equal(manual_num(res, "X3_UCL"), 11 + 3 * 0.3 / sqrt(5), tolerance = 1e-5)
  expect_equal(manual_num(res, "X3_OUT"), 3)
  expect_equal(manual_num(res, "X3_BELOW"), 2)
  expect_equal(manual_num(res, "X3_ABOVE"), 1)

  # 4d: mean(11) lower(10) upper(12)
  expect_equal(manual_num(res, "X4_XBAR"), 11, tolerance = 1e-6)
  expect_equal(manual_num(res, "X4_LCL"), 10, tolerance = 1e-6)
  expect_equal(manual_num(res, "X4_UCL"), 12, tolerance = 1e-6)
  expect_equal(manual_num(res, "X4_OUT"), 2)
  expect_equal(manual_num(res, "X4_BELOW"), 1)
  expect_equal(manual_num(res, "X4_ABOVE"), 1)
})

test_that("qc Example 5: shewhart combined chart and r() results", {
  res <- run_manual_example(
    c(
      qc_m1_m5_input,
      "shewhart m1-m5, connect(l) mean(11) std(.4)",
      'display "SH_XBAR=" r(xbar)',
      'display "SH_LCL_X=" r(lcl_x)',
      'display "SH_UCL_X=" r(ucl_x)',
      'display "SH_OUT_X=" r(out_x)',
      'display "SH_BELOW_X=" r(below_x)',
      'display "SH_ABOVE_X=" r(above_x)',
      'display "SH_CL=" r(central_line)',
      'display "SH_LCL_R=" r(lcl_r)',
      'display "SH_UCL_R=" r(ucl_r)',
      'display "SH_OUT_R=" r(out_r)',
      'display "SH_BELOW_R=" r(below_r)',
      'display "SH_ABOVE_R=" r(above_r)',
      'display "SH_N=" r(N)',
      "graph export shewhart.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Combined stored results from xchart and rchart (manual p. 13-14)
  expect_equal(manual_num(res, "SH_XBAR"), 11, tolerance = 1e-6)
  expect_equal(manual_num(res, "SH_LCL_X"), 11 - 3 * 0.4 / sqrt(5), tolerance = 1e-5)
  expect_equal(manual_num(res, "SH_UCL_X"), 11 + 3 * 0.4 / sqrt(5), tolerance = 1e-5)
  expect_equal(manual_num(res, "SH_OUT_X"), 3)
  expect_equal(manual_num(res, "SH_BELOW_X"), 2)
  expect_equal(manual_num(res, "SH_ABOVE_X"), 1)
  expect_equal(manual_num(res, "SH_CL"), 0.9304, tolerance = 1e-4)
  expect_equal(manual_num(res, "SH_LCL_R"), -2.8287, tolerance = 1e-4)
  expect_equal(manual_num(res, "SH_UCL_R"), 3.6287, tolerance = 1e-4)
  expect_equal(manual_num(res, "SH_OUT_R"), 0)
  expect_equal(manual_num(res, "SH_BELOW_R"), 0)
  expect_equal(manual_num(res, "SH_ABOVE_R"), 0)
  expect_equal(manual_num(res, "SH_N"), 5)

  expect_manual_plot_saved(res, "shewhart.svg")
  svg <- read_qc_svg(res, "shewhart.svg")
  expect_true(!is.na(svg) && grepl("<svg\\b", svg) && grepl("</svg>", svg))
  expect_gte(count_svg_geom(svg), 10L)
  expect_svg_text(svg, "Average", "shewhart X ytitle")
  expect_svg_text(svg, "Range", "shewhart R ytitle")
  expect_svg_text(svg, "Sample", "shewhart xtitle")
  expect_svg_text(svg, "3 units are out of control.", "shewhart X note")
  expect_svg_text(svg, "0 units are out of control.", "shewhart R note")
})
