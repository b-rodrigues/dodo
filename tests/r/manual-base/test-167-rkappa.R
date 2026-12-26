# Stata 19 Base Reference Manual — kappa
# https://www.stata.com/manuals/rkappa.pdf
#
# Full coverage of runnable manual examples:
#   Example 1 (rate2.dta): tabulate rada radb; kap rada radb
#   Example 2 (rate2.dta): kap rada radb, wgt(w)
#   Example 3 (rate2.dta): kap rada radb, wgt(w2)
#   Example 4 (rate2.dta): kapwgt xm ...; kapwgt xm; kap rada radb, wgt(xm)
#   Technical note 1 (inline via tabi): tabi ..., replace; list in 1/5;
#     kap row col [fweight=pop]; rename/label; kap rada radb [fweight=pop], tab
#   Technical note 2 (rate2no3.dta): tabulate ratera raterb;
#     kap ratera raterb, wgt(w); kap ratera raterb, wgt(w) absolute
#   Example 5 (p612.dta): generate neg = raters-pos; kappa pos neg; kappa neg pos
#   Example 6 (p615.dta): list; kappa cat1-cat3
#   Example 7 (p615b.dta): list; kap rater1 rater2 rater3 rater4 rater5
#   Example 8 (rvary.dta): list; kappa cat1-cat3
#   Example 9 (rvary2.dta): list; kap rater1-rater5

test_that("kappa: Examples 1-4 unweighted and weighted kappa (rate2.dta)", {
  res <- run_manual_example(
    c(
      'use "rate2.dta", clear',
      "tabulate rada radb",
      "kap rada radb",
      'display "E1_N=" r(N)',
      'display "E1_PO=" %10.6f r(prop_o)',
      'display "E1_PE=" %10.6f r(prop_e)',
      'display "E1_K=" %10.6f r(kappa)',
      'display "E1_SE=" %10.6f r(se)',
      'display "E1_Z=" %10.6f r(z)',
      "kap rada radb, wgt(w)",
      'display "E2_N=" r(N)',
      'display "E2_PO=" %10.6f r(prop_o)',
      'display "E2_PE=" %10.6f r(prop_e)',
      'display "E2_K=" %10.6f r(kappa)',
      'display "E2_SE=" %10.6f r(se)',
      'display "E2_Z=" %10.6f r(z)',
      "kap rada radb, wgt(w2)",
      'display "E3_N=" r(N)',
      'display "E3_PO=" %10.6f r(prop_o)',
      'display "E3_PE=" %10.6f r(prop_e)',
      'display "E3_K=" %10.6f r(kappa)',
      'display "E3_SE=" %10.6f r(se)',
      'display "E3_Z=" %10.6f r(z)',
      "kapwgt xm 1 \\ .8 1 \\ 0 0 1 \\ 0 0 .8 1",
      "kapwgt xm",
      "kap rada radb, wgt(xm)",
      'display "E4_N=" r(N)',
      'display "E4_PO=" %10.6f r(prop_o)',
      'display "E4_PE=" %10.6f r(prop_e)',
      'display "E4_K=" %10.6f r(kappa)',
      'display "E4_SE=" %10.6f r(se)',
      'display "E4_Z=" %10.6f r(z)'
    ),
    data = "rate2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: tabulate rada radb
  expect_manual_output_match(res, "Normal\\s+21\\s+12\\s+0\\s+0\\s+33")
  expect_manual_output_match(res, "Benign\\s+4\\s+17\\s+1\\s+0\\s+22")
  expect_manual_output_match(res, "Suspect\\s+3\\s+9\\s+15\\s+2\\s+29")
  expect_manual_output_match(res, "Cancer\\s+0\\s+0\\s+0\\s+1\\s+1")
  expect_manual_output_match(res, "Total\\s+28\\s+38\\s+16\\s+3\\s+85")

  # Example 1: kap rada radb header, row, and stored r()
  expect_manual_output_match(res, "Expected")
  expect_manual_output_match(res, "Agreement\\s+agreement\\s+Kappa\\s+Std\\. err\\.\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "63\\.53%\\s+30\\.82%\\s+0\\.4728\\s+0\\.0694\\s+6\\.81\\s+0\\.0000")
  expect_equal(manual_num(res, "E1_N"), 85)
  expect_equal(manual_num(res, "E1_PO"), 0.635294, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_PE"), 0.308235, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_K"), 0.4728, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_SE"), 0.0694, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_Z"), 6.81, tolerance = 5e-3)

  # Example 2: wgt(w) matrix, row, and stored r()
  expect_manual_output_match(res, "Ratings weighted by:")
  expect_manual_output_match(res, "1\\.0000\\s+0\\.6667\\s+0\\.3333\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.6667\\s+1\\.0000\\s+0\\.6667\\s+0\\.3333")
  expect_manual_output_match(res, "0\\.3333\\s+0\\.6667\\s+1\\.0000\\s+0\\.6667")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.3333\\s+0\\.6667\\s+1\\.0000")
  expect_manual_output_match(res, "86\\.67%\\s+69\\.11%\\s+0\\.5684\\s+0\\.0788\\s+7\\.22\\s+0\\.0000")
  expect_equal(manual_num(res, "E2_N"), 85)
  expect_equal(manual_num(res, "E2_PO"), 0.866667, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_PE"), 0.691073, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_K"), 0.5684, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_SE"), 0.0788, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_Z"), 7.22, tolerance = 5e-3)

  # Example 3: wgt(w2) matrix, row, and stored r()
  expect_manual_output_match(res, "1\\.0000\\s+0\\.8889\\s+0\\.5556\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.8889\\s+1\\.0000\\s+0\\.8889\\s+0\\.5556")
  expect_manual_output_match(res, "0\\.5556\\s+0\\.8889\\s+1\\.0000\\s+0\\.8889")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.5556\\s+0\\.8889\\s+1\\.0000")
  expect_manual_output_match(res, "94\\.77%\\s+84\\.09%\\s+0\\.6714\\s+0\\.1079\\s+6\\.22\\s+0\\.0000")
  expect_equal(manual_num(res, "E3_N"), 85)
  expect_equal(manual_num(res, "E3_PO"), 0.947712, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_PE"), 0.840854, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_K"), 0.6714, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_SE"), 0.1079, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_Z"), 6.22, tolerance = 5e-3)

  # Example 4: kapwgt xm display (lower triangle) + kap rada radb, wgt(xm)
  expect_manual_output_match(res, "^\\s*1\\.0000\\s*$")
  expect_manual_output_match(res, "^\\s*0\\.8000\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "^\\s*0\\.0000\\s+0\\.0000\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "^\\s*0\\.0000\\s+0\\.0000\\s+0\\.8000\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "1\\.0000\\s+0\\.8000\\s+0\\.0000\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.8000\\s+1\\.0000\\s+0\\.0000\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.0000\\s+1\\.0000\\s+0\\.8000")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.0000\\s+0\\.8000\\s+1\\.0000")
  expect_manual_output_match(res, "80\\.47%\\s+52\\.67%\\s+0\\.5874\\s+0\\.0865\\s+6\\.79\\s+0\\.0000")
  expect_equal(manual_num(res, "E4_N"), 85)
  expect_equal(manual_num(res, "E4_PO"), 0.804706, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_PE"), 0.526671, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_K"), 0.5874, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_SE"), 0.0865, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_Z"), 6.79, tolerance = 5e-3)
})

test_that("kappa: Technical note 1 tabi, fweight, rename/label, and tab option", {
  res <- run_manual_example(
    c(
      "tabi 21 12 0 0 \\ 4 17 1 0 \\ 3 9 15 2 \\ 0 0 0 1, replace",
      "list in 1/5",
      "kap row col [fweight=pop]",
      'display "FW_N=" r(N)',
      'display "FW_PO=" %10.6f r(prop_o)',
      'display "FW_PE=" %10.6f r(prop_e)',
      'display "FW_K=" %10.6f r(kappa)',
      'display "FW_SE=" %10.6f r(se)',
      'display "FW_Z=" %10.6f r(z)',
      "rename row rada",
      "rename col radb",
      'label var rada "Radiologist A\'s assessment"',
      'label var radb "Radiologist B\'s assessment"',
      "label define assess 1 normal 2 benign 3 suspect 4 cancer",
      "label values rada assess",
      "label values radb assess",
      'label data "Altman, page 403"',
      "kap rada radb [fweight=pop], tab",
      'display "TAB_N=" r(N)',
      'display "TAB_K=" %10.6f r(kappa)',
      'display "TAB_SE=" %10.6f r(se)',
      'display "TAB_Z=" %10.6f r(z)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabi output
  expect_manual_output_match(res, "Pearson chi2\\(9\\)\\s*=\\s*77\\.8111\\s+Pr\\s*=\\s*0\\.000")
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+21")
  expect_manual_output_match(res, "5\\.\\s+2\\s+1\\s+4")

  # fweight kap output + stored r()
  expect_manual_output_match(res, "63\\.53%\\s+30\\.82%\\s+0\\.4728\\s+0\\.0694\\s+6\\.81\\s+0\\.0000")
  expect_equal(manual_num(res, "FW_N"), 85)
  expect_equal(manual_num(res, "FW_PO"), 0.635294, tolerance = 5e-5)
  expect_equal(manual_num(res, "FW_PE"), 0.308235, tolerance = 5e-5)
  expect_equal(manual_num(res, "FW_K"), 0.4728, tolerance = 5e-5)
  expect_equal(manual_num(res, "FW_SE"), 0.0694, tolerance = 5e-5)
  expect_equal(manual_num(res, "FW_Z"), 6.81, tolerance = 5e-3)

  # tab option shows value-labeled table before kappa output
  expect_manual_output_match(res, "normal\\s+21\\s+12\\s+0\\s+0\\s+33")
  expect_manual_output_match(res, "benign\\s+4\\s+17\\s+1\\s+0\\s+22")
  expect_manual_output_match(res, "suspect\\s+3\\s+9\\s+15\\s+2\\s+29")
  expect_manual_output_match(res, "cancer\\s+0\\s+0\\s+0\\s+1\\s+1")
  expect_manual_output_match(res, "Total\\s+28\\s+38\\s+16\\s+3\\s+85")
  expect_equal(manual_num(res, "TAB_N"), 85)
  expect_equal(manual_num(res, "TAB_K"), 0.4728, tolerance = 5e-5)
  expect_equal(manual_num(res, "TAB_SE"), 0.0694, tolerance = 5e-5)
  expect_equal(manual_num(res, "TAB_Z"), 6.81, tolerance = 5e-3)
})

test_that("kappa: Technical note 2 absolute option (rate2no3.dta)", {
  res <- run_manual_example(
    c(
      'use "rate2no3.dta", clear',
      "tabulate ratera raterb",
      "kap ratera raterb, wgt(w)",
      'display "REL_N=" r(N)',
      'display "REL_PO=" %10.6f r(prop_o)',
      'display "REL_PE=" %10.6f r(prop_e)',
      'display "REL_K=" %10.6f r(kappa)',
      'display "REL_SE=" %10.6f r(se)',
      'display "REL_Z=" %10.6f r(z)',
      "kap ratera raterb, wgt(w) absolute",
      'display "ABS_N=" r(N)',
      'display "ABS_PO=" %10.6f r(prop_o)',
      'display "ABS_PE=" %10.6f r(prop_e)',
      'display "ABS_K=" %10.6f r(kappa)',
      'display "ABS_SE=" %10.6f r(se)',
      'display "ABS_Z=" %10.6f r(z)'
    ),
    data = "rate2no3"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Tabulation
  expect_manual_output_match(res, "1\\s+6\\s+4\\s+3\\s+13")
  expect_manual_output_match(res, "2\\s+5\\s+3\\s+3\\s+11")
  expect_manual_output_match(res, "4\\s+1\\s+1\\s+26\\s+28")
  expect_manual_output_match(res, "Total\\s+12\\s+8\\s+32\\s+52")

  # Without absolute
  expect_manual_output_match(res, "1\\.0000\\s+0\\.5000\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.5000\\s+1\\.0000\\s+0\\.5000")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.5000\\s+1\\.0000")
  expect_manual_output_match(res, "79\\.81%\\s+57\\.17%\\s+0\\.5285\\s+0\\.1169\\s+4\\.52\\s+0\\.0000")
  expect_equal(manual_num(res, "REL_N"), 52)
  expect_equal(manual_num(res, "REL_PO"), 0.798077, tolerance = 5e-5)
  expect_equal(manual_num(res, "REL_PE"), 0.571746, tolerance = 5e-5)
  expect_equal(manual_num(res, "REL_K"), 0.5285, tolerance = 5e-5)
  expect_equal(manual_num(res, "REL_SE"), 0.1169, tolerance = 5e-5)
  expect_equal(manual_num(res, "REL_Z"), 4.52, tolerance = 5e-3)

  # With absolute
  expect_manual_output_match(res, "1\\.0000\\s+0\\.6667\\s+0\\.0000")
  expect_manual_output_match(res, "0\\.6667\\s+1\\.0000\\s+0\\.3333")
  expect_manual_output_match(res, "0\\.0000\\s+0\\.3333\\s+1\\.0000")
  expect_manual_output_match(res, "81\\.41%\\s+55\\.08%\\s+0\\.5862\\s+0\\.1209\\s+4\\.85\\s+0\\.0000")
  expect_equal(manual_num(res, "ABS_N"), 52)
  expect_equal(manual_num(res, "ABS_PO"), 0.814103, tolerance = 5e-5)
  expect_equal(manual_num(res, "ABS_PE"), 0.550789, tolerance = 5e-5)
  expect_equal(manual_num(res, "ABS_K"), 0.5862, tolerance = 5e-5)
  expect_equal(manual_num(res, "ABS_SE"), 0.1209, tolerance = 5e-5)
  expect_equal(manual_num(res, "ABS_Z"), 4.85, tolerance = 5e-3)
})

test_that("kappa: Example 5 two ratings, multiple raters (p612.dta)", {
  res <- run_manual_example(
    c(
      'use "p612.dta", clear',
      "generate neg = raters-pos",
      "kappa pos neg",
      'display "E5A_K=" %10.6f r(kappa)',
      'display "E5A_SE=" %10.6f r(se)',
      'display "E5A_Z=" %10.6f r(z)',
      "kappa neg pos",
      'display "E5B_K=" %10.6f r(kappa)',
      'display "E5B_SE=" %10.6f r(se)',
      'display "E5B_Z=" %10.6f r(z)'
    ),
    data = "p612"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-outcomes, multiple raters:")
  expect_manual_output_match(res, "Kappa\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "0\\.5415\\s+5\\.28\\s+0\\.0000")
  expect_equal(manual_num(res, "E5A_K"), 0.541545, tolerance = 5e-5)
  expect_equal(manual_num(res, "E5A_SE"), 0.102623, tolerance = 5e-5)
  expect_equal(manual_num(res, "E5A_Z"), 5.277024, tolerance = 5e-3)
  expect_equal(manual_num(res, "E5B_K"), 0.541545, tolerance = 5e-5)
  expect_equal(manual_num(res, "E5B_SE"), 0.102623, tolerance = 5e-5)
  expect_equal(manual_num(res, "E5B_Z"), 5.277024, tolerance = 5e-3)
})

test_that("kappa: Example 6 multiple ratings, constant raters, kappa (p615.dta)", {
  res <- run_manual_example(
    c(
      'use "p615.dta", clear',
      "list",
      "kappa cat1-cat3",
      'display "E6_K=" %10.6f r(kappa)',
      'display "E6_SE=" %10.6f r(se)',
      'display "E6_Z=" %10.6f r(z)'
    ),
    data = "p615"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Outcome\\s+Kappa\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "Category 1\\s+0\\.2917\\s+2\\.92\\s+0\\.0018")
  expect_manual_output_match(res, "Category 2\\s+0\\.6711\\s+6\\.71\\s+0\\.0000")
  expect_manual_output_match(res, "Category 3\\s+0\\.3490\\s+3\\.49\\s+0\\.0002")
  expect_manual_output_match(res, "combined\\s+0\\.4179\\s+5\\.83\\s+0\\.0000")
  expect_equal(manual_num(res, "E6_K"), 0.417892, tolerance = 5e-5)
  expect_equal(manual_num(res, "E6_SE"), 0.071653, tolerance = 5e-5)
  expect_equal(manual_num(res, "E6_Z"), 5.832205, tolerance = 5e-3)
})

test_that("kappa: Example 7 multiple ratings, constant raters, kap (p615b.dta)", {
  res <- run_manual_example(
    c(
      'use "p615b.dta", clear',
      "list",
      "kap rater1 rater2 rater3 rater4 rater5",
      'display "E7_N=" r(N)',
      'display "E7_K=" %10.6f r(kappa)',
      'display "E7_SE=" %10.6f r(se)',
      'display "E7_Z=" %10.6f r(z)'
    ),
    data = "p615b"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "There are 5 raters per subject:")
  expect_manual_output_match(res, "Outcome\\s+Kappa\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "\\b1\\s+0\\.2917\\s+2\\.92\\s+0\\.0018")
  expect_manual_output_match(res, "\\b2\\s+0\\.6711\\s+6\\.71\\s+0\\.0000")
  expect_manual_output_match(res, "\\b3\\s+0\\.3490\\s+3\\.49\\s+0\\.0002")
  expect_manual_output_match(res, "combined\\s+0\\.4179\\s+5\\.83\\s+0\\.0000")
  expect_equal(manual_num(res, "E7_N"), 10)
  expect_equal(manual_num(res, "E7_K"), 0.417892, tolerance = 5e-5)
  expect_equal(manual_num(res, "E7_SE"), 0.071653, tolerance = 5e-5)
  expect_equal(manual_num(res, "E7_Z"), 5.832205, tolerance = 5e-3)
})

test_that("kappa: Example 8 multiple ratings, varying raters, kappa (rvary.dta)", {
  res <- run_manual_example(
    c(
      'use "rvary.dta", clear',
      "list",
      "kappa cat1-cat3",
      'display "E8_K=" %10.6f r(kappa)',
      'display "E8_SE=" r(se)',
      'display "E8_Z=" r(z)'
    ),
    data = "rvary"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Outcome\\s+Kappa\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "Category 1\\s+0\\.2685\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "Category 2\\s+0\\.6457\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "Category 3\\s+0\\.2938\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "combined\\s+0\\.3816\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "Note: Number of ratings per subject vary; cannot calculate test")
  expect_equal(manual_num(res, "E8_K"), 0.3816, tolerance = 5e-5)
  expect_identical(manual_tag(res, "E8_SE"), ".")
  expect_identical(manual_tag(res, "E8_Z"), ".")
})

test_that("kappa: Example 9 multiple ratings, varying raters, kap (rvary2.dta)", {
  res <- run_manual_example(
    c(
      'use "rvary2.dta", clear',
      "list",
      "kap rater1-rater5",
      'display "E9_N=" r(N)',
      'display "E9_K=" %10.6f r(kappa)',
      'display "E9_SE=" r(se)',
      'display "E9_Z=" r(z)'
    ),
    data = "rvary2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "There are between 3 and 5 \\(median = 5\\.00\\) raters per subject:")
  expect_manual_output_match(res, "Outcome\\s+Kappa\\s+Z\\s+Prob>Z")
  expect_manual_output_match(res, "\\b1\\s+0\\.2685\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "\\b2\\s+0\\.6457\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "\\b3\\s+0\\.2938\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "combined\\s+0\\.3816\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "Note: Number of ratings per subject vary; cannot calculate test")
  expect_equal(manual_num(res, "E9_N"), 10)
  expect_equal(manual_num(res, "E9_K"), 0.3816, tolerance = 5e-5)
  expect_identical(manual_tag(res, "E9_SE"), ".")
  expect_identical(manual_tag(res, "E9_Z"), ".")
})

test_that("kappa: R oracle recomputes all manual kappa formulas", {
  # Two-rater unweighted & weighted (rate2.dta)
  d <- as.data.frame(haven::read_dta(manual_data_path("rate2")))
  tab <- table(d$rada, d$radb)
  expect_equal(dim(d), c(85L, 4L))
  expect_equal(as.vector(tab), c(21L, 4L, 3L, 0L, 12L, 17L, 9L, 0L,
                                   0L, 1L, 15L, 0L, 0L, 0L, 2L, 1L))
  n <- sum(tab); p <- tab / n
  po <- sum(diag(p)); pe <- sum(rowSums(p) * colSums(p))
  expect_equal(round(po * 100, 2), 63.53)
  expect_equal(round(pe * 100, 2), 30.82)
  expect_equal(round((po - pe) / (1 - pe), 4), 0.4728)

  weights <- list(
    w = outer(1:4, 1:4, function(i, j) 1 - abs(i - j) / 3),
    w2 = outer(1:4, 1:4, function(i, j) 1 - ((i - j) / 3)^2),
    xm = matrix(c(1, .8, 0, 0,
                  .8, 1, 0, 0,
                  0, 0, 1, .8,
                  0, 0, .8, 1), 4, byrow = TRUE)
  )
  expected <- list(
    w = c(86.67, 69.11, 0.5684),
    w2 = c(94.77, 84.09, 0.6714),
    xm = c(80.47, 52.67, 0.5874)
  )
  for (nm in names(weights)) {
    W <- weights[[nm]]
    po_w <- sum(p * W)
    pe_w <- sum(outer(rowSums(p), colSums(p)) * W)
    expect_equal(round(po_w * 100, 2), expected[[nm]][1])
    expect_equal(round(pe_w * 100, 2), expected[[nm]][2])
    expect_equal(round((po_w - pe_w) / (1 - pe_w), 4), expected[[nm]][3])
  }

  # Multiple-rater binary (p612.dta)
  p612 <- haven::read_dta(manual_data_path("p612"))
  m_i <- as.numeric(p612$raters); x_i <- as.numeric(p612$pos)
  n <- length(m_i); m <- mean(m_i); pp <- sum(x_i) / (n * m); qq <- 1 - pp
  B <- sum((x_i - m_i * pp)^2 / m_i) / n
  W <- sum(x_i * (m_i - x_i) / m_i) / (n * (m - 1))
  kap <- (B - W) / (B + (m - 1) * W)
  mH <- 1 / mean(1 / m_i)
  se0 <- sqrt(2 * (mH - 1) + (m - mH) * (1 - 4 * pp * qq) / (m * pp * qq)) / ((m - 1) * sqrt(n * mH))
  expect_equal(round(kap, 4), 0.5415)
  expect_equal(round(kap / se0, 2), 5.28)

  # Multiple-rater constant m (p615.dta)
  p615 <- as.matrix(haven::read_dta(manual_data_path("p615"))[, c("cat1", "cat2", "cat3")])
  n <- nrow(p615); m <- rowSums(p615)[1]
  pj <- colSums(p615) / (n * m); qj <- 1 - pj
  kj <- sapply(1:3, function(j) {
    xi <- p615[, j]; pp <- pj[j]
    B <- sum((xi - m * pp)^2 / m) / n
    W <- sum(xi * (m - xi) / m) / (n * (m - 1))
    (B - W) / (B + (m - 1) * W)
  })
  kc <- sum(pj * qj * kj) / sum(pj * qj)
  sec <- sqrt(2) / (sum(pj * qj) * sqrt(n * m * (m - 1))) * sqrt(sum(pj * qj)^2 - sum(pj * qj * (qj - pj)))
  expect_equal(unname(round(kj, 4)), c(0.2917, 0.6711, 0.3490))
  expect_equal(round(kc, 4), 0.4179)
  expect_equal(round(kc / sec, 2), 5.83)

  # Multiple-rater varying m (rvary.dta)
  rv <- as.matrix(haven::read_dta(manual_data_path("rvary"))[, c("cat1", "cat2", "cat3")])
  mi <- rowSums(rv); n <- nrow(rv); m <- mean(mi)
  pj <- colSums(rv) / (n * m); qj <- 1 - pj
  kj <- sapply(1:3, function(j) {
    xi <- rv[, j]; pp <- pj[j]
    B <- sum((xi - mi * pp)^2 / mi) / n
    W <- sum(xi * (mi - xi) / mi) / (n * (m - 1))
    (B - W) / (B + (m - 1) * W)
  })
  kc <- sum(pj * qj * kj) / sum(pj * qj)
  expect_equal(unname(round(kj, 4)), c(0.2685, 0.6457, 0.2938))
  expect_equal(round(kc, 4), 0.3816)
})
