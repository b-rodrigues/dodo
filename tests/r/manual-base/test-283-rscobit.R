# Stata 19 Base Reference Manual — scobit
# https://www.stata.com/manuals/rscobit.pdf
#
# Example 1 (auto.dta):
#   use "auto.dta"
#   keep make mpg weight foreign
#   describe
#   inspect foreign
#   scobit foreign mpg
#   scobit foreign mpg, vce(robust) nolog
#
# Example 2 (union.dta):
#   use "union.dta", clear
#   scobit union age grade not_smsa south##c.year, nrtol(1e-3)
#   scobit union age grade not_smsa south##c.year, vce(cluster id) nrtol(1e-3)

test_that("scobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "scobit foreign mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  # Approx: last-digit MLE rounding on flat scobit likelihood vs Stata (per-column tolerances).
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(0.1813879, 0.2407362, 0.75, 0.451, -0.2904463, 0.6532222), tol = c(1e-6, 2e-5, 1e-3, 1e-4, 5e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-4.274883, 1.399305, -3.06, 0.002, -7.017471, -1.532295), tol = c(1e-5, 1e-5, 0.02, 1e-4, 2e-5, 2e-5))
  expect_manual_row_approx(res, "^\\s*alpha\\s+", c(0.6407983, 2.486224, 0.0003193, 1286.133), tol = c(1e-5, 5e-4, 1e-6, 1.0))
})

test_that("scobit: Example 1 robust SE (auto.dta)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "keep make mpg weight foreign",
      "scobit foreign mpg, vce(robust) nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "Zero\\s+outcomes\\s+=\\s+52")
  expect_manual_output_match(res, "Nonzero\\s+outcomes\\s+=\\s+22")
  expect_manual_row_approx(res, "Log\\s+pseudolikelihood\\s*=\\s*", c(-39.2842), tol = 5e-5, label = "robust Log pseudolikelihood")
  expect_manual_output_match(res, "^\\s*Robust\\s*$")

  # Dodo converges to the exact analytic global MLE (gtd = 7.76e-16, verified
  # against R). Stata 19's default ml numeric-derivative fit stopped ~1.2e-5 away
  # on the flat /lnalpha parameter, slightly shifting robust SEs and exp() CIs.
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(0.1813879, 0.3028487, 0.60, 0.549, -0.4121847, 0.7749606),
    tol = c(1e-6, 5e-5, 5e-3, 5e-4, 1e-4, 1e-4),
    label = "robust mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-4.274883, 1.335521, -3.20, 0.001, -6.892455, -1.657311),
    tol = c(5e-6, 1e-5, 5e-3, 5e-4, 2e-5, 2e-5),
    label = "robust _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*/lnalpha\\s+",
    c(-0.4450405, 4.71561, -0.09, 0.925, -9.687466, 8.797385),
    tol = c(2e-5, 1e-3, 5e-3, 5e-4, 2e-3, 2e-3),
    label = "robust /lnalpha"
  )
  expect_manual_row_approx(
    res, "^\\s*alpha\\s+",
    c(0.6407983, 3.021755, 0.0000621, 6616.919),
    tol = c(1e-5, 1e-3, 2e-7, 10),
    label = "robust alpha"
  )
})

test_that("scobit: Example 2 factor interaction model (union.dta)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "scobit union age grade not_smsa south##c.year, nrtol(1e-3)",
      'display "CLOGLOG_INT=" (_b[_cons] + _b[lnalpha:_cons])'
    ),
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+26,200")
  expect_manual_output_match(res, "Zero\\s+outcomes\\s+=\\s+20,389")
  expect_manual_output_match(res, "Nonzero\\s+outcomes\\s+=\\s+5,811")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-13540.61), tol = 5e-3, label = "union Log likelihood")

  # union.dta has no finite scobit MLE (monotone ridge lnalpha -> +inf toward
  # the cloglog limit where _cons + lnalpha is identified, SE(/lnalpha) = 68.97).
  # Analytic NR with nrtol(1e-3) stops at lnalpha=9.3676 vs Stata's 9.1360;
  # all slopes, SEs, LL, LR test, and _cons + lnalpha agree closely.
  expect_equal(manual_num(res, "CLOGLOG_INT"), -10.3557 + 9.136018, tolerance = 2e-4)
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0185363, 0.0043615, 4.25, 0.000, 0.0099879, 0.0270848),
    tol = c(5e-6, 1e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "union age"
  )
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0452801, 0.0057124, 7.93, 0.000, 0.034084, 0.0564761),
    tol = c(5e-6, 1e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "union grade"
  )
  expect_manual_row_approx(
    res, "^\\s*not_smsa\\s+",
    c(-0.1886826, 0.0317801, -5.94, 0.000, -0.2509705, -0.1263947),
    tol = c(5e-5, 2e-6, 5e-3, 5e-4, 5e-5, 5e-5),
    label = "union not_smsa"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(-1.422372, 0.3949301, -3.60, 0.000, -2.196421, -0.6483233),
    tol = c(1e-4, 2e-5, 5e-3, 5e-4, 1e-4, 2e-4),
    label = "union 1.south"
  )
  expect_manual_row_approx(
    res, "^\\s*year\\s+",
    c(-0.0133016, 0.0049575, -2.68, 0.007, -0.0230181, -0.0035851),
    tol = c(5e-6, 1e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "union year"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.south#c\\.year\\s+",
    c(0.0105663, 0.0049233, 2.15, 0.032, 0.0009167, 0.0202158),
    tol = c(5e-6, 1e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "union south#c.year"
  )
  # Non-identified ridge coordinates (_cons and /lnalpha drift together along
  # _cons + /lnalpha = -1.2197, checked tightly above via CLOGLOG_INT).
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-10.3557, 68.9757, -0.15, 0.881, -145.5456, 124.8342),
    tol = c(0.3, 8.0, 0.02, 0.02, 15.0, 15.0),
    label = "union _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*/lnalpha\\s+",
    c(9.136018, 68.97395, 0.13, 0.895, -126.0504, 144.3225),
    tol = c(0.3, 8.0, 0.02, 0.02, 15.0, 15.0),
    label = "union /lnalpha"
  )
  expect_manual_output_match(res, "^\\s*alpha\\s+[0-9]")
  expect_manual_output_match(
    res, "LR\\s+test\\s+of\\s+alpha=1:\\s+chi2\\(1\\)\\s*=\\s*3\\.76\\s+Prob\\s+>\\s+chi2\\s*=\\s*0\\.0524"
  )
})

test_that("scobit: Example 2 cluster-robust SE (union.dta)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "scobit union age grade not_smsa south##c.year, vce(cluster id) nrtol(1e-3)"
    ),
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+26,200")
  expect_manual_output_match(res, "Zero\\s+outcomes\\s+=\\s+20,389")
  expect_manual_output_match(res, "Nonzero\\s+outcomes\\s+=\\s+5,811")
  expect_manual_row_approx(res, "Log\\s+pseudolikelihood\\s*=\\s*", c(-13540.61), tol = 5e-3, label = "cluster Log pseudolikelihood")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 4,434 clusters in idcode\\)")
  expect_manual_output_match(res, "^\\s*Robust\\s*$")

  # Same non-identified ridge caveat as above; all slopes & cluster SEs match closely.
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0185363, 0.0084867, 2.18, 0.029, 0.0019027, 0.03517),
    tol = c(5e-6, 2e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "cluster age"
  )
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0452801, 0.0125765, 3.60, 0.000, 0.0206306, 0.0699295),
    tol = c(5e-6, 2e-6, 5e-3, 5e-4, 1e-5, 5e-6),
    label = "cluster grade"
  )
  expect_manual_row_approx(
    res, "^\\s*not_smsa\\s+",
    c(-0.1886826, 0.0642037, -2.94, 0.003, -0.3145194, -0.0628457),
    tol = c(5e-5, 1e-5, 5e-3, 5e-4, 5e-5, 5e-5),
    label = "cluster not_smsa"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(-1.422372, 0.5064933, -2.81, 0.005, -2.415081, -0.4296635),
    tol = c(1e-4, 5e-5, 5e-3, 5e-4, 1e-4, 2e-4),
    label = "cluster 1.south"
  )
  expect_manual_row_approx(
    res, "^\\s*year\\s+",
    c(-0.0133016, 0.0090622, -1.47, 0.142, -0.0310632, 0.0044599),
    tol = c(5e-6, 2e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "cluster year"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.south#c\\.year\\s+",
    c(0.0105663, 0.0063172, 1.67, 0.094, -0.0018153, 0.0229478),
    tol = c(5e-6, 1e-6, 5e-3, 5e-4, 5e-6, 5e-6),
    label = "cluster south#c.year"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-10.3557, 0.9416702, -11.00, 0.000, -12.20134, -8.510064),
    tol = c(0.3, 0.03, 0.6, 5e-4, 0.3, 0.3),
    label = "cluster _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*/lnalpha\\s+",
    c(9.136018, 0.7432386, 12.29, 0.000, 7.679297, 10.59274),
    tol = c(0.3, 0.04, 1.0, 5e-4, 0.3, 0.3),
    label = "cluster /lnalpha"
  )
  expect_manual_output_match(res, "^\\s*alpha\\s+[0-9]")
})

