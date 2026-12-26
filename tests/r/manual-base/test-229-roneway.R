# Stata 19 Base Reference Manual — oneway
# https://www.stata.com/manuals/roneway.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (apple.dta, pp. 3-4):
#     use "apple.dta"
#     describe
#     list, abbreviate(10)
#     oneway weight treatment
#   Example 2 (apple.dta, p. 5):
#     oneway weight treatment, tabulate
#   Example 3 (apple.dta, p. 6):
#     oneway weight treatment, bonferroni
#   Example 4 (apple.dta, p. 7):
#     oneway weight treatment, noanova scheffe
#   Example 5 (apple.dta, p. 7):
#     oneway weight treatment, noanova sidak
#   Example 6 (census8.dta, p. 8):
#     use "census8.dta"
#     oneway drate region [w=pop], tabulate
#   Stored results (p. 9):
#     r(N), r(F), r(df_r), r(mss), r(df_m), r(rss), r(chi2bart), r(df_bart), r(ANOVA)

test_that("oneway Ex 1: describe, list, ANOVA table, and r() scalars (apple.dta, pp. 3-4, 9)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "describe",
      "list, abbreviate(10)",
      "oneway weight treatment",
      'display "R_N=" r(N)',
      'display "R_F=" r(F)',
      'display "R_DF_M=" r(df_m)',
      'display "R_DF_R=" r(df_r)',
      'display "R_MSS=" r(mss)',
      'display "R_RSS=" r(rss)',
      'display "R_CHI2BART=" r(chi2bart)',
      'display "R_DF_BART=" r(df_bart)'
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # describe (p. 3)
  expect_manual_output_match(res, "Observations:\\s+10")
  expect_manual_output_match(res, "Variables:\\s+2")
  expect_manual_output_match(res, "treatment\\s+int\\s+%8\\.0g\\s+Fertilizer")
  expect_manual_output_match(res, "weight\\s+double\\s+%10\\.0g\\s+Average weight in grams")

  # list, abbreviate(10) — all 10 rows (p. 4)
  expect_manual_output_match(res, "treatment\\s+weight")
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(1, 117.5), tol = 0, label = "obs 1")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+", c(1, 113.8), tol = 0, label = "obs 2")
  expect_manual_row_approx(res, "^\\s*3\\.\\s+", c(1, 104.4), tol = 0, label = "obs 3")
  expect_manual_row_approx(res, "^\\s*4\\.\\s+", c(2, 48.9), tol = 0, label = "obs 4")
  expect_manual_row_approx(res, "^\\s*5\\.\\s+", c(2, 50.4), tol = 0, label = "obs 5")
  expect_manual_row_approx(res, "^\\s*6\\.\\s+", c(2, 58.9), tol = 0, label = "obs 6")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+", c(3, 70.4), tol = 0, label = "obs 7")
  expect_manual_row_approx(res, "^\\s*8\\.\\s+", c(3, 86.9), tol = 0, label = "obs 8")
  expect_manual_row_approx(res, "^\\s*9\\.\\s+", c(4, 87.7), tol = 0, label = "obs 9")
  expect_manual_row_approx(res, "^\\s*10\\.\\s+", c(4, 67.3), tol = 0, label = "obs 10")

  # ANOVA table (p. 4)
  expect_manual_output_match(res, "Analysis of variance")
  expect_manual_output_match(res, "Source\\s+SS\\s+df\\s+MS\\s+F\\s+Prob > F")
  expect_manual_row_approx(
    res, "^\\s*Between groups\\s+",
    c(5295.54433, 3, 1765.18144, 21.46, 0.0013),
    tol = c(5e-6, 0, 5e-6, 0.005, 5e-5),
    label = "Between groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Within groups\\s+",
    c(493.591667, 6, 82.2652778),
    tol = c(5e-7, 0, 5e-8),
    label = "Within groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Total\\s+",
    c(5789.136, 9, 643.237333),
    tol = c(5e-4, 0, 5e-7),
    label = "Total"
  )
  expect_manual_output_match(res, "Bartlett's equal-variances test: chi2\\(3\\) =\\s+1\\.3900\\s+Prob>chi2 = 0\\.708")

  # Stored r() scalars (p. 9) — exact R oracle values
  expect_equal(manual_num(res, "R_N"), 10)
  expect_equal(manual_num(res, "R_DF_M"), 3)
  expect_equal(manual_num(res, "R_DF_R"), 6)
  expect_equal(manual_num(res, "R_MSS"), 5295.5443333333, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_RSS"), 493.5916666667, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_F"), 21.4571869460, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2BART"), 1.3900162772, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_BART"), 3)
})

test_that("oneway Ex 1: stored r(ANOVA) matrix (p. 9)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "oneway weight treatment",
      "matrix list r(ANOVA)"
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(ANOVA\\)\\[")
})

test_that("oneway Ex 2: tabulate option (apple.dta, p. 5)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "oneway weight treatment, tabulate"
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Summary of Average weight in grams")
  expect_manual_output_match(res, "Fertilizer\\s+Mean\\s+Std\\.\\s+dev\\.\\s+Freq\\.")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(111.9, 6.7535176, 3), tol = c(0.05, 5e-8, 0), label = "treat 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(52.733333, 5.3928966, 3), tol = c(5e-7, 5e-8, 0), label = "treat 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(78.65, 11.667262, 2), tol = c(0.005, 5e-7, 0), label = "treat 3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(77.5, 14.424978, 2), tol = c(0.05, 5e-7, 0), label = "treat 4")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(80.62, 25.362124, 10), tol = c(0.005, 5e-7, 0), label = "tab Total")
  expect_manual_output_match(res, "Analysis of variance")
  expect_manual_output_match(res, "Bartlett's equal-variances test: chi2\\(3\\) =\\s+1\\.3900\\s+Prob>chi2 = 0\\.708")
})

test_that("oneway Ex 3: bonferroni multiple-comparison test (apple.dta, p. 6)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "oneway weight treatment, bonferroni"
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Analysis of variance")
  expect_manual_output_match(res, "Comparison of Average weight in grams by Fertilizer")
  expect_manual_output_match(res, "\\(Bonferroni\\)")
  expect_manual_output_match(res, "Col Mean\\s+1\\s+2\\s+3")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-59.1667), tol = 5e-5, label = "bonf row 2")
  expect_manual_output_match(res, "^\\s*0\\.001\\s*$")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-33.25, 25.9167), tol = c(0.005, 5e-5), label = "bonf row 3")
  expect_manual_output_match(res, "^\\s*0\\.042\\s+0\\.122\\s*$")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(-34.4, 24.7667, -1.15), tol = c(0.05, 5e-5, 0.005), label = "bonf row 4")
  expect_manual_output_match(res, "^\\s*0\\.036\\s+0\\.146\\s+1\\.000\\s*$")
})

test_that("oneway Ex 4: noanova scheffe multiple-comparison test (apple.dta, p. 7)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "oneway weight treatment, noanova scheffe"
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # noanova suppresses the ANOVA table
  expect_false(any(grepl("Analysis of variance", res$lines, perl = TRUE)))
  expect_manual_output_match(res, "Comparison of Average weight in grams by Fertilizer")
  expect_manual_output_match(res, "\\(Scheffe\\)")
  expect_manual_output_match(res, "Col Mean\\s+1\\s+2\\s+3")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-59.1667), tol = 5e-5, label = "scheffe row 2")
  expect_manual_output_match(res, "^\\s*0\\.001\\s*$")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-33.25, 25.9167), tol = c(0.005, 5e-5), label = "scheffe row 3")
  expect_manual_output_match(res, "^\\s*0\\.039\\s+0\\.101\\s*$")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(-34.4, 24.7667, -1.15), tol = c(0.05, 5e-5, 0.005), label = "scheffe row 4")
  expect_manual_output_match(res, "^\\s*0\\.034\\s+0\\.118\\s+0\\.999\\s*$")
})

test_that("oneway Ex 5: noanova sidak multiple-comparison test (apple.dta, p. 7)", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "oneway weight treatment, noanova sidak"
    ),
    data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # noanova suppresses the ANOVA table
  expect_false(any(grepl("Analysis of variance", res$lines, perl = TRUE)))
  expect_manual_output_match(res, "Comparison of Average weight in grams by Fertilizer")
  expect_manual_output_match(res, "\\(Sidak\\)")
  expect_manual_output_match(res, "Col Mean\\s+1\\s+2\\s+3")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-59.1667), tol = 5e-5, label = "sidak row 2")
  expect_manual_output_match(res, "^\\s*0\\.001\\s*$")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-33.25, 25.9167), tol = c(0.005, 5e-5), label = "sidak row 3")
  expect_manual_output_match(res, "^\\s*0\\.041\\s+0\\.116\\s*$")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(-34.4, 24.7667, -1.15), tol = c(0.05, 5e-5, 0.005), label = "sidak row 4")
  expect_manual_output_match(res, "^\\s*0\\.035\\s+0\\.137\\s+1\\.000\\s*$")
})

test_that("oneway Ex 6: analytic weights with tabulate (census8.dta, p. 8)", {
  res <- run_manual_example(
    c(
      'use "census8.dta", clear',
      "oneway drate region [w=pop], tabulate",
      'display "R_N=" r(N)',
      'display "R_DF_M=" r(df_m)',
      'display "R_DF_R=" r(df_r)',
      'display "R_MSS=" r(mss)',
      'display "R_RSS=" r(rss)',
      'display "R_F=" r(F)'
    ),
    data = c("census8")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(analytic weights assumed\\)")
  expect_manual_output_match(res, "Summary of Deathrate")
  expect_manual_output_match(res, "region\\s+Mean\\s+Std\\.\\s+dev\\.\\s+Freq\\.\\s+Obs")
  expect_manual_row_approx(res, "^\\s*NE\\s+", c(97.15, 5.82, 49135283, 9), tol = c(0.005, 0.005, 0, 0), label = "NE")
  expect_manual_row_approx(res, "^\\s*N Cntrl\\s+", c(88.10, 5.58, 58865670, 12), tol = c(0.005, 0.005, 0, 0), label = "N Cntrl")
  expect_manual_row_approx(res, "^\\s*South\\s+", c(87.05, 10.40, 74734029, 16), tol = c(0.005, 0.005, 0, 0), label = "South")
  expect_manual_row_approx(res, "^\\s*West\\s+", c(75.65, 8.23, 43172490, 13), tol = c(0.005, 0.005, 0, 0), label = "West")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(87.34, 10.43, 225907472, 50), tol = c(0.005, 0.005, 0, 0), label = "Total")

  expect_manual_row_approx(
    res, "^\\s*Between groups\\s+",
    c(2360.92281, 3, 786.974272, 12.17, 0.0000),
    tol = c(5e-6, 0, 5e-7, 0.005, 5e-5),
    label = "weighted Between groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Within groups\\s+",
    c(2974.09635, 46, 64.6542685),
    tol = c(5e-6, 0, 5e-8),
    label = "weighted Within groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Total\\s+",
    c(5335.01916, 49, 108.877942),
    tol = c(5e-6, 0, 5e-7),
    label = "weighted Total"
  )
  expect_manual_output_match(res, "Bartlett's equal-variances test: chi2\\(3\\) =\\s+5\\.4971\\s+Prob>chi2 = 0\\.139")

  # Exact R oracle values for analytic weights
  expect_equal(manual_num(res, "R_N"), 50)
  expect_equal(manual_num(res, "R_DF_M"), 3)
  expect_equal(manual_num(res, "R_DF_R"), 46)
  expect_equal(manual_num(res, "R_MSS"), 2360.9228145757, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_RSS"), 2974.0963498146, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_F"), 12.1720389094, tolerance = 1e-8)
})
