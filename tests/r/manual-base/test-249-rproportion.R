# Stata 19 Base Reference Manual — proportion
# https://www.stata.com/manuals/rproportion.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (auto2.dta, p. 4):
#     use "auto2.dta"
#     proportion rep78
#     marginsplot
#   Example 2 (auto2.dta, pp. 5-6):
#     proportion rep78, over(foreign)
#     proportion rep78, over(foreign) percent
#     marginsplot, bydimension(foreign) xlabel(, angle(30))
#   Example 3 (auto2.dta, p. 6):
#     proportion rep78#foreign, percent
#   Stored results (p. 7) & Methods and formulas CI methods (pp. 8-9):
#     e(N), e(N_over), e(k_eq), e(df_r), e(rank), e(cmd), e(cmdline),
#     e(varlist), e(title), e(vce), e(properties), e(over), e(b), e(V),
#     e(_N), e(freq), e(error), r(table), citype(), noheader, coeflegend

test_that("proportion Ex 1: rep78 table output (auto2.dta, p. 4)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Proportion\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+69")
  expect_manual_output_match(res, "\\bLogit\\b")
  expect_manual_output_match(res, "Proportion\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "^\\s*rep78\\s*$")

  expect_manual_row_approx(res, "^\\s*Poor\\s+", c(0.0289855, 0.0201966, 0.0070794, 0.1110924), tol = 5e-8, label = "Poor")
  expect_manual_row_approx(res, "^\\s*Fair\\s+", c(0.115942, 0.0385422, 0.058317, 0.2173648), tol = 5e-7, label = "Fair")
  expect_manual_row_approx(res, "^\\s*Average\\s+", c(0.4347826, 0.0596787, 0.3214848, 0.5553295), tol = 5e-8, label = "Average")
  expect_manual_row_approx(res, "^\\s*Good\\s+", c(0.2608696, 0.0528625, 0.1695907, 0.3788629), tol = 5e-8, label = "Good")
  expect_manual_row_approx(res, "^\\s*Excellent\\s+", c(0.1594203, 0.0440694, 0.0895793, 0.267702), tol = 5e-7, label = "Excellent")
})

test_that("proportion Ex 1: marginsplot after proportion rep78 (p. 4)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78",
      "marginsplot"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variables that uniquely identify proportions:\\s+rep78\\b")
})

test_that("proportion Ex 1: stored e() scalars, macros, and core matrices (p. 7)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78",
      'display "E_N=" e(N)',
      'display "E_K_EQ=" e(k_eq)',
      'display "E_DF_R=" e(df_r)',
      'display "E_RANK=" e(rank)',
      'display "E_CMD=" e(cmd)',
      'display "E_CMDLINE=" e(cmdline)',
      'display "E_VARLIST=" e(varlist)',
      'display "E_TITLE=" e(title)',
      'display "E_VCE=" e(vce)',
      'display "E_PROPS=" e(properties)',
      'display "E_ESTAT=" e(estat_cmd)',
      'display "E_MNOTOK=" e(marginsnotok)',
      "matrix eb = e(b)",
      "matrix eV = e(V)",
      "matrix eN = e(_N)",
      "matrix rt = r(table)",
      'display "B1=" eb[1,1]',
      'display "B2=" eb[1,2]',
      'display "B3=" eb[1,3]',
      'display "B4=" eb[1,4]',
      'display "B5=" eb[1,5]',
      'display "V11=" eV[1,1]',
      'display "V12=" eV[1,2]',
      'display "V33=" eV[3,3]',
      'display "V55=" eV[5,5]',
      'display "EN1=" eN[1,1]',
      'display "EN2=" eN[1,2]',
      'display "EN3=" eN[1,3]',
      'display "EN4=" eN[1,4]',
      'display "EN5=" eN[1,5]',
      'display "RT_B1=" rt[1,1]',
      'display "RT_SE1=" rt[2,1]',
      'display "RT_DF1=" rt[7,1]',
      'display "RT_LL1=" rt[5,1]',
      'display "RT_UL1=" rt[6,1]'
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "E_N"), 69)
  expect_equal(manual_num(res, "E_K_EQ"), 1)
  expect_equal(manual_num(res, "E_DF_R"), 68)
  expect_equal(manual_num(res, "E_RANK"), 4)
  expect_identical(manual_tag(res, "E_CMD"), "proportion")
  expect_identical(manual_tag(res, "E_CMDLINE"), "proportion rep78")
  expect_identical(manual_tag(res, "E_VARLIST"), "rep78")
  expect_identical(manual_tag(res, "E_TITLE"), "Proportion estimation")
  expect_identical(manual_tag(res, "E_VCE"), "analytic")
  expect_identical(manual_tag(res, "E_PROPS"), "b V")
  expect_false(is.na(manual_tag(res, "E_ESTAT")) || manual_tag(res, "E_ESTAT") %in% c("", "."))
  expect_false(is.na(manual_tag(res, "E_MNOTOK")) || manual_tag(res, "E_MNOTOK") %in% c("", "."))

  # Exact multinomial proportions k / 69 for k = (2, 8, 30, 18, 11)
  k <- c(2, 8, 30, 18, 11)
  p <- k / 69
  expect_equal(manual_num(res, "B1"), p[1], tolerance = 1e-10)
  expect_equal(manual_num(res, "B2"), p[2], tolerance = 1e-10)
  expect_equal(manual_num(res, "B3"), p[3], tolerance = 1e-10)
  expect_equal(manual_num(res, "B4"), p[4], tolerance = 1e-10)
  expect_equal(manual_num(res, "B5"), p[5], tolerance = 1e-10)

  # Exact covariance matrix (diag(p) - p p') / n
  V <- (diag(p) - p %*% t(p)) / 69
  expect_equal(manual_num(res, "V11"), V[1, 1], tolerance = 1e-10)
  expect_equal(manual_num(res, "V12"), V[1, 2], tolerance = 1e-10)
  expect_equal(manual_num(res, "V33"), V[3, 3], tolerance = 1e-10)
  expect_equal(manual_num(res, "V55"), V[5, 5], tolerance = 1e-10)

  # e(_N) nonmissing obs vector
  expect_equal(manual_num(res, "EN1"), 69)
  expect_equal(manual_num(res, "EN5"), 69)

  # r(table) matches displayed logit CI and point estimate
  expect_equal(manual_num(res, "RT_B1"), p[1], tolerance = 1e-10)
  expect_equal(manual_num(res, "RT_SE1"), sqrt(V[1, 1]), tolerance = 1e-10)
  expect_equal(manual_num(res, "RT_DF1"), 68)
  expect_equal(manual_num(res, "RT_LL1"), 0.0070794, tolerance = 5e-8)
  expect_equal(manual_num(res, "RT_UL1"), 0.1110924, tolerance = 5e-8)
})

test_that("proportion Ex 1: stored e(freq) and e(error) matrices (p. 7)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78",
      "matrix list e(freq)",
      "matrix list e(error)"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "e\\(freq\\)\\[1,5\\]")
  expect_manual_row_approx(res, "^\\s*r1\\s+", c(2, 8, 30, 18, 11), tol = 0, label = "e(freq)")
  expect_manual_output_match(res, "e\\(error\\)\\[1,5\\]")
  expect_manual_row_approx(res, "^\\s*r1\\s+", c(0, 0, 0, 0, 0), tol = 0, label = "e(error)")
})

test_that("proportion Ex 2a: over(foreign) table and stored results (p. 5)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78, over(foreign)",
      'display "E_N=" e(N)',
      'display "E_N_OVER=" e(N_over)',
      'display "E_OVER=" e(over)',
      'display "E_DF_R=" e(df_r)',
      'display "E_RANK=" e(rank)',
      "matrix eb = e(b)",
      "matrix eN = e(_N)",
      'display "B_DOM1=" eb[1,1]',
      'display "B_FOR1=" eb[1,2]',
      'display "B_DOM3=" eb[1,5]',
      'display "B_FOR5=" eb[1,10]',
      'display "EN_DOM=" eN[1,1]',
      'display "EN_FOR=" eN[1,2]'
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Proportion\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+69")
  expect_manual_output_match(res, "\\bLogit\\b")
  expect_manual_output_match(res, "Proportion\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "^\\s*rep78@foreign\\s*$")

  expect_manual_row_approx(res, "^\\s*Poor Domestic\\s+", c(0.0416667, 0.0288424, 0.0101825, 0.1552326), tol = 5e-8, label = "Poor Domestic")
  expect_manual_output_match(res, "Poor Foreign\\s+0\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Fair Domestic\\s+", c(0.1666667, 0.0537914, 0.084534, 0.3022522), tol = 5e-7, label = "Fair Domestic")
  expect_manual_output_match(res, "Fair Foreign\\s+0\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Average Domestic\\s+", c(0.5625, 0.0716027, 0.4184154, 0.6967587), tol = 5e-5, label = "Average Domestic")
  expect_manual_row_approx(res, "^\\s*Average Foreign\\s+", c(0.1428571, 0.0763604, 0.0458191, 0.3664757), tol = 5e-8, label = "Average Foreign")
  expect_manual_row_approx(res, "^\\s*Good Domestic\\s+", c(0.1875, 0.0563367, 0.0993684, 0.3255432), tol = 5e-5, label = "Good Domestic")
  expect_manual_row_approx(res, "^\\s*Good Foreign\\s+", c(0.4285714, 0.1079898, 0.2372889, 0.6438783), tol = 5e-8, label = "Good Foreign")
  expect_manual_row_approx(res, "^\\s*Excellent Domestic\\s+", c(0.0416667, 0.0288424, 0.0101825, 0.1552326), tol = 5e-8, label = "Excellent Domestic")
  expect_manual_row_approx(res, "^\\s*Excellent Foreign\\s+", c(0.4285714, 0.1079898, 0.2372889, 0.6438783), tol = 5e-8, label = "Excellent Foreign")

  expect_equal(manual_num(res, "E_N"), 69)
  expect_equal(manual_num(res, "E_N_OVER"), 2)
  expect_identical(manual_tag(res, "E_OVER"), "foreign")
  expect_equal(manual_num(res, "E_DF_R"), 68)
  expect_equal(manual_num(res, "E_RANK"), 6)
  expect_equal(manual_num(res, "B_DOM1"), 2 / 48, tolerance = 1e-10)
  expect_equal(manual_num(res, "B_FOR1"), 0, tolerance = 1e-10)
  expect_equal(manual_num(res, "B_DOM3"), 27 / 48, tolerance = 1e-10)
  expect_equal(manual_num(res, "B_FOR5"), 9 / 21, tolerance = 1e-10)
  expect_equal(manual_num(res, "EN_DOM"), 48)
  expect_equal(manual_num(res, "EN_FOR"), 21)
})

test_that("proportion Ex 2b: over(foreign) percent (p. 5)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78, over(foreign) percent"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Percent\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+69")
  expect_manual_output_match(res, "\\bLogit\\b")
  expect_manual_output_match(res, "Percent\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "^\\s*rep78@foreign\\s*$")

  expect_manual_row_approx(res, "^\\s*Poor Domestic\\s+", c(4.17, 2.88, 1.02, 15.52), tol = 0.005, label = "Poor Domestic %")
  expect_manual_output_match(res, "Poor Foreign\\s+0\\.00\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Fair Domestic\\s+", c(16.67, 5.38, 8.45, 30.23), tol = 0.005, label = "Fair Domestic %")
  expect_manual_output_match(res, "Fair Foreign\\s+0\\.00\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Average Domestic\\s+", c(56.25, 7.16, 41.84, 69.68), tol = 0.005, label = "Average Domestic %")
  expect_manual_row_approx(res, "^\\s*Average Foreign\\s+", c(14.29, 7.64, 4.58, 36.65), tol = 0.005, label = "Average Foreign %")
  expect_manual_row_approx(res, "^\\s*Good Domestic\\s+", c(18.75, 5.63, 9.94, 32.55), tol = 0.005, label = "Good Domestic %")
  expect_manual_row_approx(res, "^\\s*Good Foreign\\s+", c(42.86, 10.80, 23.73, 64.39), tol = 0.005, label = "Good Foreign %")
  expect_manual_row_approx(res, "^\\s*Excellent Domestic\\s+", c(4.17, 2.88, 1.02, 15.52), tol = 0.005, label = "Excellent Domestic %")
  expect_manual_row_approx(res, "^\\s*Excellent Foreign\\s+", c(42.86, 10.80, 23.73, 64.39), tol = 0.005, label = "Excellent Foreign %")
})

test_that("proportion Ex 2c: marginsplot bydimension(foreign) (p. 6)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78, over(foreign) percent",
      "marginsplot, bydimension(foreign) xlabel(, angle(30))"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variables that uniquely identify proportions:\\s+rep78\\s+foreign\\b")
})

test_that("proportion Ex 3: interaction rep78#foreign, percent (p. 6)", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78#foreign, percent"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Percent\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+69")
  expect_manual_output_match(res, "\\bLogit\\b")
  expect_manual_output_match(res, "Percent\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "^\\s*rep78#foreign\\s*$")

  expect_manual_row_approx(res, "^\\s*Poor#Domestic\\s+", c(2.90, 2.02, 0.71, 11.11), tol = 0.005, label = "Poor#Domestic")
  expect_manual_output_match(res, "Poor#Foreign\\s+0\\.00\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Fair#Domestic\\s+", c(11.59, 3.85, 5.83, 21.74), tol = 0.005, label = "Fair#Domestic")
  expect_manual_output_match(res, "Fair#Foreign\\s+0\\.00\\s+\\(no observations\\)")
  expect_manual_row_approx(res, "^\\s*Average#Domestic\\s+", c(39.13, 5.88, 28.21, 51.26), tol = 0.005, label = "Average#Domestic")
  expect_manual_row_approx(res, "^\\s*Average#Foreign\\s+", c(4.35, 2.46, 1.38, 12.86), tol = 0.005, label = "Average#Foreign")
  expect_manual_row_approx(res, "^\\s*Good#Domestic\\s+", c(13.04, 4.05, 6.85, 23.44), tol = 0.005, label = "Good#Domestic")
  expect_manual_row_approx(res, "^\\s*Good#Foreign\\s+", c(13.04, 4.05, 6.85, 23.44), tol = 0.005, label = "Good#Foreign")
  expect_manual_row_approx(res, "^\\s*Excellent#Domestic\\s+", c(2.90, 2.02, 0.71, 11.11), tol = 0.005, label = "Excellent#Domestic")
  expect_manual_row_approx(res, "^\\s*Excellent#Foreign\\s+", c(13.04, 4.05, 6.85, 23.44), tol = 0.005, label = "Excellent#Foreign")
})

test_that("proportion options: citype() matches Methods and formulas (pp. 8-9)", {
  # For Poor (k = 2, n = 69), unweighted formulas use z_{1-alpha/2} / alpha/2
  # for wilson, exact, jeffreys, and agresti (pp. 8-9).
  k <- 2
  n <- 69
  p <- k / n
  se <- sqrt(p * (1 - p) / n)
  z <- qnorm(0.975)

  lo_wilson <- (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
  hi_wilson <- (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)

  lo_exact <- qbeta(0.025, k, n - k + 1)
  hi_exact <- qbeta(0.975, k + 1, n - k)

  lo_jeffreys <- qbeta(0.025, k + 0.5, n - k + 0.5)
  hi_jeffreys <- qbeta(0.975, k + 0.5, n - k + 0.5)

  kt <- k + z^2 / 2
  nt <- n + z^2
  pt <- kt / nt
  lo_agresti <- pt - z * sqrt(pt * (1 - pt) / nt)
  hi_agresti <- pt + z * sqrt(pt * (1 - pt) / nt)

  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "proportion rep78, citype(wilson)"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bWilson\\b")
  expect_manual_row_approx(res, "^\\s*Poor\\s+", c(p, se, lo_wilson, hi_wilson), tol = 5e-8, label = "wilson Poor")

  res_ex <- run_manual_example(
    c('use "auto2.dta", clear', "proportion rep78, citype(exact)"),
    data = c("auto2")
  )
  on.exit(unlink(res_ex$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_ex$status, 0L, info = res_ex$output)
  expect_manual_output_match(res_ex, "\\bExact\\b")
  expect_manual_row_approx(res_ex, "^\\s*Poor\\s+", c(p, se, lo_exact, hi_exact), tol = 5e-8, label = "exact Poor")

  res_jf <- run_manual_example(
    c('use "auto2.dta", clear', "proportion rep78, citype(jeffreys)"),
    data = c("auto2")
  )
  on.exit(unlink(res_jf$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_jf$status, 0L, info = res_jf$output)
  expect_manual_output_match(res_jf, "\\bJeffreys\\b")
  expect_manual_row_approx(res_jf, "^\\s*Poor\\s+", c(p, se, lo_jeffreys, hi_jeffreys), tol = 5e-8, label = "jeffreys Poor")

  res_ag <- run_manual_example(
    c('use "auto2.dta", clear', "proportion rep78, citype(agresti)"),
    data = c("auto2")
  )
  on.exit(unlink(res_ag$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_ag$status, 0L, info = res_ag$output)
  expect_manual_output_match(res_ag, "Agresti")
  expect_manual_row_approx(res_ag, "^\\s*Poor\\s+", c(p, se, lo_agresti, hi_agresti), tol = 5e-8, label = "agresti Poor")
})

test_that("proportion options: noheader and coeflegend (pp. 2-3)", {
  res_nh <- run_manual_example(
    c('use "auto2.dta", clear', "proportion rep78, noheader"),
    data = c("auto2")
  )
  on.exit(unlink(res_nh$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_nh$status, 0L, info = res_nh$output)
  expect_false(any(grepl("Proportion\\s+estimation", res_nh$lines, perl = TRUE)))
  expect_manual_row_approx(res_nh, "^\\s*Poor\\s+", c(0.0289855, 0.0201966, 0.0070794, 0.1110924), tol = 5e-8, label = "noheader Poor")

  res_cl <- run_manual_example(
    c('use "auto2.dta", clear', "proportion rep78, coeflegend"),
    data = c("auto2")
  )
  on.exit(unlink(res_cl$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_cl$status, 0L, info = res_cl$output)
  expect_manual_output_match(res_cl, "Legend")
  expect_manual_output_match(res_cl, "_b\\[")
})
