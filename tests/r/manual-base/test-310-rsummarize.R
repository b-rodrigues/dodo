# Stata 19 Base Reference Manual — summarize
# https://www.stata.com/manuals/rsummarize.pdf
#
# Example 1: summarize with the separator() option
#   use "auto2.dta", clear
#   summarize mpg
#   summarize, separator(4)
#
# Example 2: summarize with the detail option
#   summarize mpg, detail
#
# Example 3: summarize with the by prefix
#   by foreign: summarize mpg weight
#   by foreign: summarize mpg, detail
#
# Technical note: format option
#   summarize price weight
#   format price weight %9.2fc
#   summarize price weight, format
#
# Example 4: summarize with factor variables
#   summarize i.rep78
#
# Example 5: summarize with weights
#   use "census.dta", clear
#   summarize medage
#   summarize medage [w=pop]
#
# Example 6: summarize with weights and the detail option
#   summarize medage [w=pop], detail
#
# Technical note: meanonly option
#   program mean
#     summarize `1', meanonly
#     display " mean = " r(mean)
#   end
#   mean price

test_that("summarize: manual example 1 basic and separator(4) with r()", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "summarize mpg",
      'display "R_N=" r(N)',
      'display "R_SUMW=" r(sum_w)',
      'display "R_MEAN=" %12.6f r(mean)',
      'display "R_VAR=" %12.6f r(Var)',
      'display "R_SD=" %12.6f r(sd)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_SUM=" r(sum)',
      "summarize, separator(4)"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(74, 21.2973, 5.785503, 12, 41),
    tol = c(0, 1e-4, 1e-6, 0, 0), label = "mpg"
  )
  expect_manual_output_match(res, "^\\s*make\\s+0\\s*$")
  expect_manual_row_approx(
    res, "^\\s*price\\s+",
    c(74, 6165.257, 2949.496, 3291, 15906),
    tol = c(0, 1e-3, 1e-3, 0, 0), label = "price"
  )
  expect_manual_row_approx(
    res, "^\\s*rep78\\s+",
    c(69, 3.405797, 0.9899323, 1, 5),
    tol = c(0, 1e-6, 1e-7, 0, 0), label = "rep78"
  )
  expect_manual_row_approx(
    res, "^\\s*headroom\\s+",
    c(74, 2.993243, 0.8459948, 1.5, 5),
    tol = c(0, 1e-6, 1e-7, 0, 0), label = "headroom"
  )
  expect_manual_row_approx(
    res, "^\\s*trunk\\s+",
    c(74, 13.75676, 4.277404, 5, 23),
    tol = c(0, 1e-5, 1e-6, 0, 0), label = "trunk"
  )
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(74, 3019.459, 777.1936, 1760, 4840),
    tol = c(0, 1e-3, 1e-4, 0, 0), label = "weight"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(74, 187.9324, 22.26634, 142, 233),
    tol = c(0, 1e-4, 1e-5, 0, 0), label = "length"
  )
  expect_manual_row_approx(
    res, "^\\s*turn\\s+",
    c(74, 39.64865, 4.399354, 31, 51),
    tol = c(0, 1e-5, 1e-6, 0, 0), label = "turn"
  )
  expect_manual_row_approx(
    res, "^\\s*displacement\\s+",
    c(74, 197.2973, 91.83722, 79, 425),
    tol = c(0, 1e-4, 1e-5, 0, 0), label = "displacement"
  )
  expect_manual_row_approx(
    res, "^\\s*gear_ratio\\s+",
    c(74, 3.014865, 0.4562871, 2.19, 3.89),
    tol = c(0, 1e-6, 1e-7, 0, 0), label = "gear_ratio"
  )
  expect_manual_row_approx(
    res, "^\\s*foreign\\s+",
    c(74, 0.2972973, 0.4601885, 0, 1),
    tol = c(0, 1e-7, 1e-7, 0, 0), label = "foreign"
  )

  # Stored r() results for `summarize mpg`
  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_SUMW"), 74)
  expect_equal(manual_num(res, "R_MEAN"), 21.297297, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_VAR"), 33.472047, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SD"), 5.785503, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_MIN"), 12)
  expect_equal(manual_num(res, "R_MAX"), 41)
  expect_equal(manual_num(res, "R_SUM"), 1576)
})

test_that("summarize: manual example 2 detail option and all r() scalars", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "summarize mpg, detail",
      'display "R_N=" r(N)',
      'display "R_SUMW=" r(sum_w)',
      'display "R_MEAN=" %12.6f r(mean)',
      'display "R_VAR=" %12.6f r(Var)',
      'display "R_SD=" %12.6f r(sd)',
      'display "R_SKEW=" %12.7f r(skewness)',
      'display "R_KURT=" %12.6f r(kurtosis)',
      'display "R_SUM=" r(sum)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_P1=" r(p1)',
      'display "R_P5=" r(p5)',
      'display "R_P10=" r(p10)',
      'display "R_P25=" r(p25)',
      'display "R_P50=" r(p50)',
      'display "R_P75=" r(p75)',
      'display "R_P90=" r(p90)',
      'display "R_P95=" r(p95)',
      'display "R_P99=" r(p99)'
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Mileage \\(mpg\\)")
  expect_manual_output_match(res, "Percentiles\\s+Smallest")
  expect_manual_output_match(res, "1%\\s+12\\s+12")
  expect_manual_output_match(res, "5%\\s+14\\s+12")
  expect_manual_output_match(res, "10%\\s+14\\s+14\\s+Obs\\s+74")
  expect_manual_output_match(res, "25%\\s+18\\s+14\\s+Sum of wgt\\.\\s+74")
  expect_manual_output_match(res, "50%\\s+20\\s+Mean\\s+21\\.2973")
  expect_manual_output_match(res, "Largest\\s+Std\\. dev\\.\\s+5\\.785503")
  expect_manual_output_match(res, "75%\\s+25\\s+34")
  expect_manual_output_match(res, "90%\\s+29\\s+35\\s+Variance\\s+33\\.47205")
  expect_manual_output_match(res, "95%\\s+34\\s+35\\s+Skewness\\s+\\.9487176")
  expect_manual_output_match(res, "99%\\s+41\\s+41\\s+Kurtosis\\s+3\\.975005")

  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_SUMW"), 74)
  expect_equal(manual_num(res, "R_MEAN"), 21.297297, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_VAR"), 33.472047, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SD"), 5.785503, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SKEW"), 0.9487176, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_KURT"), 3.975005, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SUM"), 1576)
  expect_equal(manual_num(res, "R_MIN"), 12)
  expect_equal(manual_num(res, "R_MAX"), 41)
  expect_equal(manual_num(res, "R_P1"), 12)
  expect_equal(manual_num(res, "R_P5"), 14)
  expect_equal(manual_num(res, "R_P10"), 14)
  expect_equal(manual_num(res, "R_P25"), 18)
  expect_equal(manual_num(res, "R_P50"), 20)
  expect_equal(manual_num(res, "R_P75"), 25)
  expect_equal(manual_num(res, "R_P90"), 29)
  expect_equal(manual_num(res, "R_P95"), 34)
  expect_equal(manual_num(res, "R_P99"), 41)
})

test_that("summarize: manual example 3 by prefix with and without detail", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "by foreign: summarize mpg weight",
      "by foreign: summarize mpg, detail",
      'display "R_N=" r(N)',
      'display "R_MEAN=" %12.5f r(mean)',
      'display "R_P25=" r(p25)',
      'display "R_P50=" r(p50)',
      'display "R_P75=" r(p75)',
      'display "R_VAR=" %12.5f r(Var)',
      'display "R_SKEW=" %12.6f r(skewness)',
      'display "R_KURT=" %12.5f r(kurtosis)'
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "-> foreign = Domestic")
  expect_manual_output_match(res, "-> foreign = Foreign")

  # Basic by-group rows
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+(?=52\\b)",
    c(52, 19.82692, 4.743297, 12, 34),
    tol = c(0, 1e-5, 1e-6, 0, 0), label = "Domestic mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*weight\\s+(?=52\\b)",
    c(52, 3317.115, 695.3637, 1800, 4840),
    tol = c(0, 1e-3, 1e-4, 0, 0), label = "Domestic weight"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+(?=22\\b)",
    c(22, 24.77273, 6.611187, 14, 41),
    tol = c(0, 1e-5, 1e-6, 0, 0), label = "Foreign mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*weight\\s+(?=22\\b)",
    c(22, 2315.909, 433.0035, 1760, 3420),
    tol = c(0, 1e-3, 1e-4, 0, 0), label = "Foreign weight"
  )

  # Detail Domestic mpg
  expect_manual_output_match(res, "25%\\s+16\\.5\\s+14\\s+Sum of wgt\\.\\s+52")
  expect_manual_output_match(res, "50%\\s+19\\s+Mean\\s+19\\.82692")
  expect_manual_output_match(res, "90%\\s+26\\s+29\\s+Variance\\s+22\\.49887")
  expect_manual_output_match(res, "95%\\s+29\\s+30\\s+Skewness\\s+\\.7712432")
  expect_manual_output_match(res, "99%\\s+34\\s+34\\s+Kurtosis\\s+3\\.441459")

  # Detail Foreign mpg
  expect_manual_output_match(res, "25%\\s+21\\s+18\\s+Sum of wgt\\.\\s+22")
  expect_manual_output_match(res, "50%\\s+24\\.5\\s+Mean\\s+24\\.77273")
  expect_manual_output_match(res, "90%\\s+35\\s+35\\s+Variance\\s+43\\.70779")
  expect_manual_output_match(res, "95%\\s+35\\s+35\\s+Skewness\\s+\\.657329")
  expect_manual_output_match(res, "99%\\s+41\\s+41\\s+Kurtosis\\s+3\\.10734")

  # Stored r() reflects the last by-group (Foreign)
  expect_equal(manual_num(res, "R_N"), 22)
  expect_equal(manual_num(res, "R_MEAN"), 24.77273, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_P25"), 21)
  expect_equal(manual_num(res, "R_P50"), 24.5)
  expect_equal(manual_num(res, "R_P75"), 28)
  expect_equal(manual_num(res, "R_VAR"), 43.70779, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_SKEW"), 0.657329, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_KURT"), 3.10734, tolerance = 1e-5)
})

test_that("summarize: technical note format option", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "summarize price weight",
      "format price weight %9.2fc",
      "summarize price weight, format"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "weight\\s+74\\s+3019\\.459\\s+777\\.1936\\s+1760\\s+4840")
  expect_manual_output_match(res, "price\\s+74\\s+6,165\\.26\\s+2,949\\.50\\s+3,291\\.00\\s+15,906\\.00")
  expect_manual_output_match(res, "weight\\s+74\\s+3,019\\.46\\s+777\\.19\\s+1,760\\.00\\s+4,840\\.00")
})

test_that("summarize: manual example 4 factor variable i.rep78", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "summarize i.rep78"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_row_approx(
    res, "^\\s*Poor\\s+",
    c(69, 0.0289855, 0.1689948, 0, 1),
    tol = c(0, 1e-7, 1e-7, 0, 0), label = "Poor"
  )
  expect_manual_row_approx(
    res, "^\\s*Fair\\s+",
    c(69, 0.115942, 0.3225009, 0, 1),
    tol = c(0, 1e-6, 1e-7, 0, 0), label = "Fair"
  )
  expect_manual_row_approx(
    res, "^\\s*Average\\s+",
    c(69, 0.4347826, 0.4993602, 0, 1),
    tol = c(0, 1e-7, 1e-7, 0, 0), label = "Average"
  )
  expect_manual_row_approx(
    res, "^\\s*Good\\s+",
    c(69, 0.2608696, 0.4423259, 0, 1),
    tol = c(0, 1e-7, 1e-7, 0, 0), label = "Good"
  )
  expect_manual_row_approx(
    res, "^\\s*Excellent\\s+",
    c(69, 0.1594203, 0.3687494, 0, 1),
    tol = c(0, 1e-7, 1e-7, 0, 0), label = "Excellent"
  )
})

test_that("summarize: manual example 5 weighted on census.dta", {
  res <- run_manual_example(
    c(
      'use "census.dta", clear',
      "summarize medage",
      "summarize medage [w=pop]",
      'display "RW_N=" r(N)',
      'display "RW_SUMW=" %12.0f r(sum_w)',
      'display "RW_MEAN=" %12.5f r(mean)',
      'display "RW_VAR=" %12.6f r(Var)',
      'display "RW_SD=" %12.5f r(sd)',
      'display "RW_MIN=" r(min)',
      'display "RW_MAX=" r(max)'
    ),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Unweighted
  expect_manual_row_approx(
    res, "^\\s*medage\\s+(?=50\\s+29)",
    c(50, 29.54, 1.693445, 24.2, 34.7),
    tol = c(0, 1e-4, 1e-6, 1e-4, 1e-4), label = "medage unweighted"
  )

  # Weighted
  expect_manual_output_match(res, "\\(analytic weights assumed\\)")
  expect_manual_row_approx(
    res, "^\\s*medage\\s+(?=50\\s+225907472)",
    c(50, 225907472, 30.11047, 1.66933, 24.2, 34.7),
    tol = c(0, 0, 1e-5, 1e-5, 1e-4, 1e-4), label = "medage weighted"
  )

  # Stored r() checks
  expect_equal(manual_num(res, "RW_N"), 50)
  expect_equal(manual_num(res, "RW_SUMW"), 225907472)
  expect_equal(manual_num(res, "RW_MEAN"), 30.11047, tolerance = 1e-5)
  expect_equal(manual_num(res, "RW_VAR"), 2.786661, tolerance = 1e-6)
  expect_equal(manual_num(res, "RW_SD"), 1.66933, tolerance = 1e-5)
  expect_equal(manual_num(res, "RW_MIN"), 24.2, tolerance = 1e-4)
  expect_equal(manual_num(res, "RW_MAX"), 34.7, tolerance = 1e-4)
})

test_that("summarize: manual example 6 weighted detail on census.dta", {
  res <- run_manual_example(
    c(
      'use "census.dta", clear',
      "summarize medage [w=pop], detail",
      'display "RD_SKEW=" %12.7f r(skewness)',
      'display "RD_KURT=" %12.6f r(kurtosis)',
      'display "RD_P1=" r(p1)',
      'display "RD_P5=" r(p5)',
      'display "RD_P10=" r(p10)',
      'display "RD_P25=" r(p25)',
      'display "RD_P50=" r(p50)',
      'display "RD_P75=" r(p75)',
      'display "RD_P90=" r(p90)',
      'display "RD_P95=" r(p95)',
      'display "RD_P99=" r(p99)'
    ),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(analytic weights assumed\\)")
  expect_manual_output_match(res, "Median age")
  expect_manual_output_match(res, "1%\\s+27\\.1\\s+24\\.2")
  expect_manual_output_match(res, "5%\\s+27\\.7\\s+26\\.1")
  expect_manual_output_match(res, "10%\\s+28\\.2\\s+27\\.1\\s+Obs\\s+50")
  expect_manual_output_match(res, "25%\\s+29\\.2\\s+27\\.4\\s+Sum of wgt\\.\\s+225907472")
  expect_manual_output_match(res, "50%\\s+29\\.9\\s+Mean\\s+30\\.11047")
  expect_manual_output_match(res, "75%\\s+30\\.9\\s+32")
  expect_manual_output_match(res, "90%\\s+32\\.1\\s+32\\.1\\s+Variance\\s+2\\.786661")
  expect_manual_output_match(res, "95%\\s+32\\.2\\s+32\\.2\\s+Skewness\\s+\\.5281972")
  expect_manual_output_match(res, "99%\\s+34\\.7\\s+34\\.7\\s+Kurtosis\\s+4\\.494223")

  expect_equal(manual_num(res, "RD_SKEW"), 0.5281972, tolerance = 1e-6)
  expect_equal(manual_num(res, "RD_KURT"), 4.494223, tolerance = 1e-5)
  expect_equal(manual_num(res, "RD_P1"), 27.1, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P5"), 27.7, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P10"), 28.2, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P25"), 29.2, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P50"), 29.9, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P75"), 30.9, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P90"), 32.1, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P95"), 32.2, tolerance = 1e-4)
  expect_equal(manual_num(res, "RD_P99"), 34.7, tolerance = 1e-4)
})

test_that("summarize: technical note meanonly inside program", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "program define mean",
      "    summarize `1', meanonly",
      '    display " mean = " r(mean)',
      "end",
      "mean price",
      'display "R_N=" r(N)',
      'display "R_SUMW=" r(sum_w)',
      'display "R_MEAN=" %12.4f r(mean)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_SUM=" r(sum)',
      'display "R_VAR=" r(Var)',
      'display "R_SD=" r(sd)'
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "mean = 6165\\.2568")
  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_SUMW"), 74)
  expect_equal(manual_num(res, "R_MEAN"), 6165.2568, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_MIN"), 3291)
  expect_equal(manual_num(res, "R_MAX"), 15906)
  expect_equal(manual_num(res, "R_SUM"), 456229)
  # meanonly skips variance calculation
  expect_identical(manual_tag(res, "R_VAR"), ".")
  expect_identical(manual_tag(res, "R_SD"), ".")
})
