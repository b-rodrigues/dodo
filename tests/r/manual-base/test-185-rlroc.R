# Stata 19 Base Reference Manual — lroc
# https://www.stata.com/manuals/rlroc.pdf
#
# Covers every runnable offline example and documented option in the manual:
#   Example 1 — heart.dta (pp. 4–5):
#     use "heart.dta"
#     logistic death i.site i.hcabg i.killip i.age
#     lroc
#   Quick start options (p. 1):
#     lroc, title(My Title)
#     lroc, nograph
#   Supported commands & sample overrides (pp. 1, 5):
#     logit, probit, if qualifier, all option
#   Example 2 — lbw3.dta with beta() (pp. 5–6):
#     use "lbw3.dta", clear
#     matrix input b = (-.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)
#     matrix colnames b = age lwt black smoke ptl ht ui _cons
#     lroc low, beta(b) nograph
#     lsens low, beta(b)

parse_lroc_svg_path <- function(svg, stroke_hex) {
  pat <- sprintf('<path d="([^"]+)"[^>]*stroke="%s"', stroke_hex)
  m <- regexec(pat, svg, perl = TRUE)
  hit <- regmatches(svg, m)[[1]]
  if (length(hit) < 2L) return(NULL)
  nums <- as.numeric(regmatches(hit[[2]], gregexpr("-?\\d+(?:\\.\\d+)?", hit[[2]], perl = TRUE))[[1]])
  if (length(nums) < 4L || length(nums) %% 2L != 0L) return(NULL)
  matrix(nums, ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("x", "y")))
}

test_that("lroc: Example 1 — logistic on heart.dta, output, r(N), r(area), and SVG (pp. 4–5)", {
  res <- run_manual_example(
    c(
      'use "heart.dta", clear',
      "logistic death i.site i.hcabg i.killip i.age",
      "lroc",
      'display "R_N=" r(N)',
      'display "R_AREA=" r(area)',
      "graph export lroc_ex1.svg, replace"
    ),
    data = c("heart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # logistic model output (p. 4)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*4,483")
  expect_manual_output_match(res, "LR chi2\\(8\\)\\s*=\\s*211\\.37")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-636\\.62553")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s*0\\.1424")
  expect_manual_row_approx(res, "^\\s*Anterior\\s+", c(1.901333, 0.3185757, 3.83, 0.000, 1.369103, 2.640464), tol = 5e-3, label = "site Anterior")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(14.29137, 5.087654, 7.47, 0.000, 7.112964, 28.71423), tol = 5e-3, label = "killip 4")
  expect_manual_row_approx(res, "^\\s*>=80\\s+", c(8.893222, 2.41752, 8.04, 0.000, 5.219991, 15.15125), tol = 5e-3, label = "age >=80")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0063961, 0.0016541, -19.54, 0.000, 0.0038529, 0.010618), tol = 5e-4, label = "_cons")

  # lroc printed output (p. 5)
  expect_manual_output_match(res, "Logistic model for death")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+4483")
  expect_manual_output_match(res, "Area\\s+under\\s+ROC\\s+curve\\s+=\\s+0\\.7965")

  # Stored r() results (p. 6)
  expect_equal(manual_num(res, "R_N"), 4483, tolerance = 0)
  expect_equal(manual_num(res, "R_AREA"), 0.7965, tolerance = 5e-5)

  # SVG export structure (p. 5)
  expect_manual_plot_saved(res, "lroc_ex1.svg")
  svg_path <- file.path(res$workdir, "lroc_ex1.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg\\b", svg, perl = TRUE) && grepl("</svg>", svg, fixed = TRUE))
    expect_true(grepl("Sensitivity", svg, fixed = TRUE), info = "Missing y-axis label Sensitivity")
    expect_true(grepl("1 - [Ss]pecificity", svg, perl = TRUE), info = "Missing x-axis label 1 - specificity")
    expect_true(grepl("Area under ROC curve = 0\\.7965", svg, perl = TRUE), info = "Missing AUC note in SVG")
    # Check ROC curve starts at (0,0) (bottom-left) and ends at (1,1) (top-right), monotone nondecreasing
    roc_pts <- parse_lroc_svg_path(svg, "#1a476f")
    ref_pts <- parse_lroc_svg_path(svg, "#90353b")
    expect_true(!is.null(roc_pts) && nrow(roc_pts) >= 20L, info = "ROC curve path missing or too few vertices")
    expect_true(!is.null(ref_pts) && nrow(ref_pts) >= 2L, info = "45-degree reference line path missing")
    if (!is.null(roc_pts) && nrow(roc_pts) >= 20L) {
      expect_true(all(diff(roc_pts[, "x"]) >= -1e-6), info = "ROC x must be nondecreasing")
      expect_true(all(diff(roc_pts[, "y"]) <= 1e-6), info = "ROC SVG y must be nonincreasing")
      expect_equal(roc_pts[1, ], ref_pts[1, ], tolerance = 0.5)
      expect_equal(roc_pts[nrow(roc_pts), ], ref_pts[nrow(ref_pts), ], tolerance = 0.5)
    }
    for (tk in c("0", "1")) {
      expect_true(grepl(sprintf(">\\s*%s(?:\\.00)?\\s*</text>", tk), svg, perl = TRUE),
                  info = paste("Missing endpoint tick label:", tk))
    }
  }
})

test_that("lroc: quick start nograph and title() options (pp. 1–3)", {
  res <- run_manual_example(
    c(
      'use "heart.dta", clear',
      "logistic death i.site i.hcabg i.killip i.age",
      "lroc, nograph",
      'display "NG_N=" r(N)',
      'display "NG_AREA=" r(area)',
      'lroc, title("My Title")',
      "graph export lroc_title.svg, replace"
    ),
    data = c("heart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NG_N"), 4483, tolerance = 0)
  expect_equal(manual_num(res, "NG_AREA"), 0.7965, tolerance = 5e-5)
  expect_manual_plot_saved(res, "lroc_title.svg")
  svg_path <- file.path(res$workdir, "lroc_title.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("My Title", svg, fixed = TRUE),
                info = "title(\"My Title\") option was ignored in exported lroc SVG")
  }
})

test_that("lroc: logit, probit, if qualifier, and all option (pp. 1, 5)", {
  res <- run_manual_example(
    c(
      'use "heart.dta", clear',
      "logit death i.site i.hcabg i.killip i.age",
      "lroc, nograph",
      'display "LOGIT_N=" r(N)',
      'display "LOGIT_AREA=" r(area)',
      "probit death i.site i.hcabg i.killip i.age",
      "lroc, nograph",
      'display "PROBIT_N=" r(N)',
      'display "PROBIT_AREA=" r(area)',
      "logistic death i.site i.hcabg i.killip i.age if age >= 2",
      "lroc, nograph",
      'display "SUB_N=" r(N)',
      'display "SUB_AREA=" r(area)',
      "lroc, all nograph",
      'display "ALL_N=" r(N)',
      'display "ALL_AREA=" r(area)'
    ),
    data = c("heart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Probit model for death")
  expect_equal(manual_num(res, "LOGIT_N"), 4483, tolerance = 0)
  expect_equal(manual_num(res, "LOGIT_AREA"), 0.7965, tolerance = 5e-5)
  # Exact probit AUC verified against R glm(..., binomial(probit)) on heart.dta
  expect_equal(manual_num(res, "PROBIT_N"), 4483, tolerance = 0)
  expect_equal(manual_num(res, "PROBIT_AREA"), 0.7999266522, tolerance = 1e-5)
  # Estimation sample override: subset has 2870 obs; `all` restores all 4483 nonmissing obs
  expect_equal(manual_num(res, "SUB_N"), 2870, tolerance = 0)
  expect_equal(manual_num(res, "ALL_N"), 4483, tolerance = 0)
  expect_gt(manual_num(res, "ALL_AREA"), 0.75)
})

test_that("lroc: Example 2 — beta() on lbw3.dta matches manual 0.7275 (pp. 5–6)", {
  res <- run_manual_example(
    c(
      'use "lbw3.dta", clear',
      "matrix input b = (-.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)",
      "matrix colnames b = age lwt black smoke ptl ht ui _cons",
      "lroc low, beta(b) nograph",
      'display "R_N=" r(N)',
      'display "R_AREA=" r(area)'
    ),
    data = c("lbw3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic model for low")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+189")
  expect_manual_output_match(res, "Area\\s+under\\s+ROC\\s+curve\\s+=\\s+0\\.7275")
  expect_equal(manual_num(res, "R_N"), 189, tolerance = 0)
  expect_equal(manual_num(res, "R_AREA"), 0.7275, tolerance = 5e-5)
})

test_that("lroc: Example 2 companion command — lsens low, beta(b) exports SVG (p. 6)", {
  res <- run_manual_example(
    c(
      'use "lbw3.dta", clear',
      "matrix input b = (-.02, -.01, 1.3, 1.1, .5, 1.8, .8, .5)",
      "matrix colnames b = age lwt black smoke ptl ht ui _cons",
      "lsens low, beta(b)",
      'display "R_N=" r(N)',
      "graph export lroc_ex2_lsens.svg, replace"
    ),
    data = c("lbw3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_N"), 189, tolerance = 0)
  expect_manual_plot_saved(res, "lroc_ex2_lsens.svg")
  svg_path <- file.path(res$workdir, "lroc_ex2_lsens.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("Sensitivity/Specificity", svg, fixed = TRUE))
    expect_true(grepl("Probability cutoff", svg, fixed = TRUE))
  }
})
