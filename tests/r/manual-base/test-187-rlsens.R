# Stata 19 Base Reference Manual — lsens
# https://www.stata.com/manuals/rlsens.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (lbw.dta, pp. 3-4):
#     use "lbw.dta"
#     logistic low age i.race smoke ui
#     lsens
#     lsens, genprob(p) gensens(sens) genspec(spec) nograph
#   Example 2 (lbw3.dta, pp. 4-5):
#     use "lbw3.dta", clear
#     matrix input b = (-0.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)
#     matrix colnames b = age lwt black smoke ptl ht ui _cons
#     lroc low, beta(b) nograph
#     lsens low, beta(b)

parse_svg_path_points <- function(svg, stroke_hex) {
  pat <- sprintf('<path d="([^"]+)"[^>]*stroke="%s"', stroke_hex)
  m <- regexec(pat, svg, perl = TRUE)
  hit <- regmatches(svg, m)[[1]]
  if (length(hit) < 2L) return(NULL)
  nums <- as.numeric(regmatches(hit[[2]], gregexpr("-?\\d+(?:\\.\\d+)?", hit[[2]], perl = TRUE))[[1]])
  if (length(nums) < 4L || length(nums) %% 2L != 0L) return(NULL)
  matrix(nums, ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("x", "y")))
}

expect_lsens_svg_structure <- function(res, filename) {
  expect_manual_plot_saved(res, filename)
  path <- file.path(res$workdir, filename)
  if (!file.exists(path)) return(invisible(NULL))
  svg <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg\\b", svg, perl = TRUE), info = "Missing <svg> root")
  expect_true(grepl("Sensitivity/Specificity", svg, fixed = TRUE), info = "Missing y-axis title")
  expect_true(grepl("Probability cutoff", svg, fixed = TRUE), info = "Missing x-axis title")
  expect_true(grepl(">Sensitivity<", svg, fixed = TRUE), info = "Missing Sensitivity legend label")
  expect_true(grepl(">Specificity<", svg, fixed = TRUE), info = "Missing Specificity legend label")
  expect_true(grepl(">0(?:\\.00)?<", svg, perl = TRUE), info = "Missing 0 tick label")
  expect_true(grepl(">1(?:\\.00)?<", svg, perl = TRUE), info = "Missing 1 tick label")

  # Verify two curve paths: sensitivity falls (top-left -> bottom-right),
  # specificity rises (bottom-left -> top-right).
  sens_pts <- parse_svg_path_points(svg, "#1a476f")
  spec_pts <- parse_svg_path_points(svg, "#90353b")
  expect_true(!is.null(sens_pts) && nrow(sens_pts) >= 2L, info = "Missing sensitivity SVG curve path")
  expect_true(!is.null(spec_pts) && nrow(spec_pts) >= 2L, info = "Missing specificity SVG curve path")
  if (!is.null(sens_pts) && nrow(sens_pts) >= 2L) {
    # SVG y increases downward: sensitivity(0)=1 is smallest y, sensitivity(1)=0 is largest y.
    expect_lt(sens_pts[1, "y"], sens_pts[nrow(sens_pts), "y"])
    expect_lt(sens_pts[1, "x"], sens_pts[nrow(sens_pts), "x"])
    expect_true(all(diff(sens_pts[, "x"]) >= -1e-6))
    expect_true(all(diff(sens_pts[, "y"]) >= -1e-6))
  }
  if (!is.null(spec_pts) && nrow(spec_pts) >= 2L) {
    # Specificity(0)=0 is largest y, specificity(1)=1 is smallest y.
    expect_gt(spec_pts[1, "y"], spec_pts[nrow(spec_pts), "y"])
    expect_lt(spec_pts[1, "x"], spec_pts[nrow(spec_pts), "x"])
    expect_true(all(diff(spec_pts[, "x"]) >= -1e-6))
    expect_true(all(diff(spec_pts[, "y"]) <= 1e-6))
  }
}

test_that("lsens: manual example 1 after logistic on lbw.dta (SVG + stored r(N) + R oracle)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age i.race smoke ui",
      "lsens, saving(lsens.gph, replace)",
      'display "R_N1=" r(N)',
      "graph export lsens.svg, replace",
      "lsens, genprob(p) gensens(sens) genspec(spec) nograph",
      'display "R_N2=" r(N)',
      "count if !missing(p, sens, spec)",
      'display "N_SENS=" r(N)',
      'save "lsens_out.dta", replace'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_N1"), 189)
  expect_equal(manual_num(res, "R_N2"), 189)
  expect_lsens_svg_structure(res, "lsens.svg")

  # Validate generated p, sens, spec against exact R glm() oracle.
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  d$race_f <- factor(as.numeric(d$race))
  fit <- glm(low ~ age + race_f + smoke + ui, data = d, family = binomial())
  p_hat <- unname(predict(fit, type = "response"))
  y <- as.numeric(d$low)
  uniq_p <- sort(unique(p_hat))
  cuts <- c(0, uniq_p, 1)
  exp_sens <- vapply(cuts, function(c0) mean(p_hat[y == 1] >= c0), numeric(1))
  exp_spec <- vapply(cuts, function(c0) mean(p_hat[y == 0] < c0), numeric(1))

  expect_equal(manual_num(res, "N_SENS"), length(cuts))

  out_path <- file.path(res$workdir, "lsens_out.dta")
  expect_true(file.exists(out_path))
  if (file.exists(out_path)) {
    od <- as.data.frame(haven::read_dta(out_path))
    keep <- !is.na(od$p) & !is.na(od$sens) & !is.na(od$spec)
    got <- od[keep, c("p", "sens", "spec")]
    got <- got[order(got$p), ]
    expect_equal(nrow(got), length(cuts))
    expect_equal(as.numeric(got$p), cuts, tolerance = 1e-6)
    expect_equal(as.numeric(got$sens), exp_sens, tolerance = 1e-6)
    expect_equal(as.numeric(got$spec), exp_spec, tolerance = 1e-6)
    # Endpoints (p=0 => sens=1, spec=0; p=1 => sens=0, spec=1).
    expect_equal(c(got$p[1], got$sens[1], got$spec[1]), c(0, 1, 0), tolerance = 1e-12)
    expect_equal(c(got$p[nrow(got)], got$sens[nrow(got)], got$spec[nrow(got)]), c(1, 0, 1), tolerance = 1e-12)
  }
})

test_that("lsens: manual example 2 beta() on lbw3.dta (lroc and lsens graph, pp. 4-5)", {
  res <- run_manual_example(
    c(
      'use "lbw3.dta", clear',
      "matrix input b = (-0.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)",
      "matrix colnames b = age lwt black smoke ptl ht ui _cons",
      "lroc low, beta(b) nograph",
      'display "ROC_N=" r(N)',
      'display "ROC_AREA=" r(area)',
      "lsens low, beta(b)",
      'display "R_N=" r(N)',
      "graph export lsens_beta.svg, replace"
    ),
    data = c("lbw3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # lroc output and stored results (p. 5).
  expect_manual_output_match(res, "Logistic model for low")
  expect_manual_output_match(res, "Number of observations\\s+=\\s+189")
  expect_manual_output_match(res, "Area under ROC curve\\s+=\\s+0\\.7275")
  expect_equal(manual_num(res, "ROC_N"), 189)
  expect_equal(manual_num(res, "ROC_AREA"), 0.7275, tolerance = 5e-5)

  # lsens stored r(N) and SVG structure.
  expect_equal(manual_num(res, "R_N"), 189)
  expect_lsens_svg_structure(res, "lsens_beta.svg")
})

test_that("lsens: manual example 2 beta() with genprob/gensens/genspec vs R oracle", {
  res <- run_manual_example(
    c(
      'use "lbw3.dta", clear',
      "matrix input b = (-0.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)",
      "matrix colnames b = age lwt black smoke ptl ht ui _cons",
      "lsens low, beta(b) genprob(p) gensens(sens) genspec(spec) nograph",
      'display "R_N=" r(N)',
      'save "lsens_beta_out.dta", replace'
    ),
    data = c("lbw3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_N"), 189)

  d <- as.data.frame(haven::read_dta(manual_data_path("lbw3")))
  eta <- -0.02 * d$age - 0.01 * d$lwt + 1.3 * d$black + 1.1 * d$smoke +
    0.5 * d$ptl + 1.8 * d$ht + 0.8 * d$ui + 0.5
  p_hat <- plogis(eta)
  y <- as.numeric(d$low)
  cuts <- c(0, sort(unique(p_hat)), 1)
  exp_sens <- vapply(cuts, function(c0) mean(p_hat[y == 1] >= c0), numeric(1))
  exp_spec <- vapply(cuts, function(c0) mean(p_hat[y == 0] < c0), numeric(1))

  out_path <- file.path(res$workdir, "lsens_beta_out.dta")
  expect_true(file.exists(out_path))
  if (file.exists(out_path)) {
    od <- as.data.frame(haven::read_dta(out_path))
    keep <- !is.na(od$p) & !is.na(od$sens) & !is.na(od$spec)
    got <- od[keep, c("p", "sens", "spec")]
    got <- got[order(got$p), ]
    expect_equal(nrow(got), length(cuts))
    expect_equal(as.numeric(got$p), cuts, tolerance = 1e-6)
    expect_equal(as.numeric(got$sens), exp_sens, tolerance = 1e-6)
    expect_equal(as.numeric(got$spec), exp_spec, tolerance = 1e-6)
  }
})
