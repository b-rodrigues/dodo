# Stata 19 Base Reference Manual — pwmean
# https://www.stata.com/manuals/rpwmean.pdf
#
# Group means (p. 5):
#   use "yield.dta"
#   pwmean yield, over(fertilizer) cimeans
#
# Pairwise differences of means (pp. 5-6):
#   pwmean yield, over(fertilizer) effects
#   pwmean yield, over(fertilizer) effects sort
#
# Group output (p. 7):
#   pwmean yield, over(fertilizer) group sort
#
# Multiple comparisons: Tukey (p. 8) and Dunnett (p. 9):
#   pwmean yield, over(fertilizer) effects sort mcompare(tukey)
#   pwmean yield, over(fertilizer) effects mcompare(dunnett)
#   pwmean yield, over(b3.fertilizer) effects mcompare(dunnett)
#
# Multiple over() variables (p. 10):
#   pwmean yield, over(fertilizer irrigation) group
#
# Equal variance assumption vs ttest (pp. 10-11):
#   ttest yield, by(irrigation)
#   pwmean yield, over(irrigation) effects
#
# Stored results e() and r() (pp. 11-12).

test_that("pwmean: cimeans, effects, effects sort, and group sort (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer) cimeans",
      "pwmean yield, over(fertilizer) effects",
      "pwmean yield, over(fertilizer) effects sort",
      "pwmean yield, over(fertilizer) group sort",
      'display "GK=" el(r(k_groups),1,1)',
      'display "G1=" r(groups1)',
      'display "G2=" r(groups2)',
      'display "G3=" r(groups3)',
      'display "G4=" r(groups4)',
      'display "G5=" r(groups5)'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Headers
  expect_manual_output_match(res, "Pairwise comparisons of means with equal variances")
  expect_manual_output_match(res, "Over:\\s+fertilizer")

  # cimeans: all 5 rows (p. 5)
  expect_manual_row_approx(res, "^\\s*10-10-10\\s+", c(41.36243, 1.124298, 39.14509, 43.57977), tol = 5e-5, label = "cimeans 10-10-10")
  expect_manual_row_approx(res, "^\\s*10-08-22\\s+", c(44.98515, 1.124298, 42.7678, 47.20249), tol = 5e-5, label = "cimeans 10-08-22")
  expect_manual_row_approx(res, "^\\s*16-04-08\\s+", c(41.85306, 1.124298, 39.63571, 44.0704), tol = 5e-5, label = "cimeans 16-04-08")
  expect_manual_row_approx(res, "^\\s*18-24-06\\s+", c(46.28523, 1.124298, 44.06789, 48.50258), tol = 5e-5, label = "cimeans 18-24-06")
  expect_manual_row_approx(res, "^\\s*29-03-04\\s+", c(40.1241, 1.124298, 37.90676, 42.34145), tol = 5e-5, label = "cimeans 29-03-04")

  # effects: all 10 pairwise rows (p. 5)
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 2.28, 0.024, 0.4869212, 6.758518), tol = 5e-4, label = "effects 10-08-22 vs 10-10-10")
  expect_manual_row_approx(res, "16-04-08 vs 10-10-10\\s+", c(0.4906299, 1.589997, 0.31, 0.758, -2.645169, 3.626428), tol = 5e-4, label = "effects 16-04-08 vs 10-10-10")
  expect_manual_row_approx(res, "18-24-06 vs 10-10-10\\s+", c(4.922803, 1.589997, 3.10, 0.002, 1.787005, 8.058602), tol = 5e-4, label = "effects 18-24-06 vs 10-10-10")
  expect_manual_row_approx(res, "29-03-04 vs 10-10-10\\s+", c(-1.238328, 1.589997, -0.78, 0.437, -4.374127, 1.89747), tol = 5e-4, label = "effects 29-03-04 vs 10-10-10")
  expect_manual_row_approx(res, "16-04-08 vs 10-08-22\\s+", c(-3.13209, 1.589997, -1.97, 0.050, -6.267889, 0.0037086), tol = 5e-4, label = "effects 16-04-08 vs 10-08-22")
  expect_manual_row_approx(res, "18-24-06 vs 10-08-22\\s+", c(1.300083, 1.589997, 0.82, 0.415, -1.835715, 4.435882), tol = 5e-4, label = "effects 18-24-06 vs 10-08-22")
  expect_manual_row_approx(res, "29-03-04 vs 10-08-22\\s+", c(-4.861048, 1.589997, -3.06, 0.003, -7.996847, -1.725249), tol = 5e-4, label = "effects 29-03-04 vs 10-08-22")
  expect_manual_row_approx(res, "18-24-06 vs 16-04-08\\s+", c(4.432173, 1.589997, 2.79, 0.006, 1.296375, 7.567972), tol = 5e-4, label = "effects 18-24-06 vs 16-04-08")
  expect_manual_row_approx(res, "29-03-04 vs 16-04-08\\s+", c(-1.728958, 1.589997, -1.09, 0.278, -4.864757, 1.406841), tol = 5e-4, label = "effects 29-03-04 vs 16-04-08")
  expect_manual_row_approx(res, "29-03-04 vs 18-24-06\\s+", c(-6.161132, 1.589997, -3.87, 0.000, -9.29693, -3.025333), tol = 5e-4, label = "effects 29-03-04 vs 18-24-06")

  # effects sort: verify ascending order of all 10 contrasts (p. 6)
  sorted_pairs <- c(
    "29-03-04 vs 18-24-06", "29-03-04 vs 10-08-22", "16-04-08 vs 10-08-22",
    "29-03-04 vs 16-04-08", "29-03-04 vs 10-10-10", "16-04-08 vs 10-10-10",
    "18-24-06 vs 10-08-22", "10-08-22 vs 10-10-10", "18-24-06 vs 16-04-08",
    "18-24-06 vs 10-10-10"
  )
  # Use last occurrence of each pair (from the sorted table).
  last_idx <- vapply(sorted_pairs, function(p) max(grep(p, res$lines, fixed = TRUE)), integer(1))
  expect_true(all(diff(last_idx) > 0L), info = paste("effects sort order wrong:", paste(last_idx, collapse = ", ")))

  # group sort: all 5 rows + footnote + r(groups#) + r(k_groups) (p. 7)
  expect_manual_output_match(res, "29-03-04\\s+40\\.1241\\s+1\\.124298\\s+A\\b")
  expect_manual_output_match(res, "10-10-10\\s+41\\.36243\\s+1\\.124298\\s+A\\b")
  expect_manual_output_match(res, "16-04-08\\s+41\\.85306\\s+1\\.124298\\s+AB\\b")
  expect_manual_output_match(res, "10-08-22\\s+44\\.98515\\s+1\\.124298\\s+BC\\b")
  expect_manual_output_match(res, "18-24-06\\s+46\\.28523\\s+1\\.124298\\s+C\\b")
  expect_manual_output_match(res, "Note: Means sharing a letter in the group label")
  expect_equal(manual_num(res, "GK"), 3, tolerance = 0)
  expect_identical(manual_tag(res, "G1"), "A")
  expect_identical(manual_tag(res, "G2"), "BC")
  expect_identical(manual_tag(res, "G3"), "AB")
  expect_identical(manual_tag(res, "G4"), "C")
  expect_identical(manual_tag(res, "G5"), "A")
})

test_that("pwmean: mcompare(tukey) effects sort (p. 8)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer) effects sort mcompare(tukey)",
      'display "MC=" r(mcmethod_vs)',
      'display "MCT=" r(mctitle_vs)'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "MC"), "tukey")
  expect_identical(manual_tag(res, "MCT"), "Tukey")

  # All 10 Tukey rows (p. 8)
  expect_manual_row_approx(res, "29-03-04 vs 18-24-06\\s+", c(-6.161132, 1.589997, -3.87, 0.001, -10.53914, -1.78312), tol = 5e-4)
  expect_manual_row_approx(res, "29-03-04 vs 10-08-22\\s+", c(-4.861048, 1.589997, -3.06, 0.021, -9.239059, -0.4830368), tol = 5e-4)
  expect_manual_row_approx(res, "16-04-08 vs 10-08-22\\s+", c(-3.13209, 1.589997, -1.97, 0.285, -7.510101, 1.245921), tol = 5e-4)
  expect_manual_row_approx(res, "29-03-04 vs 16-04-08\\s+", c(-1.728958, 1.589997, -1.09, 0.813, -6.106969, 2.649053), tol = 5e-4)
  expect_manual_row_approx(res, "29-03-04 vs 10-10-10\\s+", c(-1.238328, 1.589997, -0.78, 0.936, -5.616339, 3.139683), tol = 5e-4)
  expect_manual_row_approx(res, "16-04-08 vs 10-10-10\\s+", c(0.4906299, 1.589997, 0.31, 0.998, -3.887381, 4.868641), tol = 5e-4)
  expect_manual_row_approx(res, "18-24-06 vs 10-08-22\\s+", c(1.300083, 1.589997, 0.82, 0.925, -3.077928, 5.678095), tol = 5e-4)
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 2.28, 0.156, -0.7552913, 8.000731), tol = 5e-4)
  expect_manual_row_approx(res, "18-24-06 vs 16-04-08\\s+", c(4.432173, 1.589997, 2.79, 0.046, 0.0541623, 8.810185), tol = 5e-4)
  expect_manual_row_approx(res, "18-24-06 vs 10-10-10\\s+", c(4.922803, 1.589997, 3.10, 0.019, 0.5447922, 9.300815), tol = 5e-4)

  # Manual prints "Number of comparisons" table: fertilizer  10
  expect_manual_output_match(res, "Number of")
  expect_manual_output_match(res, "comparisons")
  expect_manual_output_match(res, "^\\s*fertilizer\\s+10\\s*$")
})

test_that("pwmean: mcompare(dunnett) default base and b3. base (p. 9)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer) effects mcompare(dunnett)",
      'display "MC=" r(mcmethod_vs)',
      'display "MCT=" r(mctitle_vs)',
      "pwmean yield, over(b3.fertilizer) effects mcompare(dunnett)"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "MC"), "dunnett")
  expect_identical(manual_tag(res, "MCT"), "Dunnett")

  # b3. base comparisons exist
  expect_manual_output_match(res, "10-10-10 vs 16-04-08\\s+-\\.4906299")
  expect_manual_output_match(res, "10-08-22 vs 16-04-08\\s+3\\.13209")
  expect_manual_output_match(res, "18-24-06 vs 16-04-08\\s+4\\.432173")
  expect_manual_output_match(res, "29-03-04 vs 16-04-08\\s+-1\\.728958")

  # Exact Dunnett p-values & CIs from manual p. 9 (4 comparisons vs 10-10-10)
  expect_manual_output_match(res, "Number of")
  expect_manual_output_match(res, "^\\s*fertilizer\\s+4\\s*$")
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 2.28, 0.079, -0.2918331, 7.537273), tol = 5e-4, label = "dunnett 10-08-22 vs 10-10-10")
  expect_manual_row_approx(res, "16-04-08 vs 10-10-10\\s+", c(0.4906299, 1.589997, 0.31, 0.994, -3.423923, 4.405183), tol = 5e-4, label = "dunnett 16-04-08 vs 10-10-10")
  expect_manual_row_approx(res, "18-24-06 vs 10-10-10\\s+", c(4.922803, 1.589997, 3.10, 0.008, 1.00825, 8.837356), tol = 5e-4, label = "dunnett 18-24-06 vs 10-10-10")
  expect_manual_row_approx(res, "29-03-04 vs 10-10-10\\s+", c(-1.238328, 1.589997, -0.78, 0.852, -5.152881, 2.676225), tol = 5e-4, label = "dunnett 29-03-04 vs 10-10-10")
})

test_that("pwmean: multiple over() variables group output (p. 10)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer irrigation) group",
      'display "G1=" r(groups1)',
      'display "G2=" r(groups2)',
      'display "G3=" r(groups3)',
      'display "G4=" r(groups4)',
      'display "G5=" r(groups5)',
      'display "G6=" r(groups6)',
      'display "G7=" r(groups7)',
      'display "G8=" r(groups8)',
      'display "G9=" r(groups9)',
      'display "G10=" r(groups10)'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Over:\\s+fertilizer irrigation")
  expect_manual_output_match(res, "fertilizer#irrigation")

  # All 10 cell means and SEs (p. 10)
  expect_manual_row_approx(res, "^\\s*10-10-10#0\\s+", c(36.91257, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*10-10-10#1\\s+", c(45.81229, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*10-08-22#0\\s+", c(38.79482, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*10-08-22#1\\s+", c(51.17547, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*16-04-08#0\\s+", c(36.34383, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*16-04-08#1\\s+", c(47.36229, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*18-24-06#0\\s+", c(41.81757, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*18-24-06#1\\s+", c(50.7529, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*29-03-04#0\\s+", c(35.69507, 1.116571), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*29-03-04#1\\s+", c(44.55313, 1.116571), tol = 5e-5)
  expect_manual_output_match(res, "Note: Means sharing a letter in the group label")

  # Verify group letter cliques are mathematically exact (same letter iff p >= 0.05)
  y <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  y$g <- interaction(y$fertilizer, y$irrigation)
  fit <- lm(yield ~ g, data = y)
  m <- aggregate(yield ~ fertilizer + irrigation, y, mean)
  ord <- order(m$fertilizer, m$irrigation)
  m <- m[ord, ]
  mse <- sum(resid(fit)^2) / df.residual(fit)
  crit_diff <- qt(0.975, df.residual(fit)) * sqrt(2 * mse / 20)
  ns <- as.matrix(dist(m$yield)) < crit_diff
  got_g <- vapply(1:10, function(i) manual_tag(res, paste0("G", i)), character(1))
  same_letter <- unname(outer(got_g, got_g, Vectorize(function(a, b) length(intersect(strsplit(a, "")[[1]], strsplit(b, "")[[1]])) > 0)))
  expect_identical(same_letter, unname(ns), info = paste("Group clique mismatch:", paste(got_g, collapse = ", ")))
})

test_that("pwmean: equal variance equivalence with ttest (pp. 10-11)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "ttest yield, by(irrigation)",
      "pwmean yield, over(irrigation) effects"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample t test with equal variances")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(100, 37.91277, 0.5300607, 5.300607, 36.86102, 38.96453), tol = 5e-5, label = "ttest 0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(100, 47.93122, 0.5630353, 5.630353, 46.81403, 49.0484), tol = 5e-5, label = "ttest 1")
  expect_manual_row_approx(res, "^\\s*Combined\\s+", c(200, 42.92199, 0.5242462, 7.413961, 41.8882, 43.95579), tol = 5e-5, label = "ttest Combined")
  expect_manual_row_approx(res, "^\\s*diff\\s+", c(-10.01844, 0.7732872, -11.54338, -8.493509), tol = 5e-5, label = "ttest diff")
  expect_manual_output_match(res, "t =\\s*-12\\.9557")
  expect_manual_output_match(res, "Degrees of freedom =\\s*198")
  expect_manual_row_approx(res, "1 vs 0\\s+", c(10.01844, 0.7732872, 12.96, 0.000, 8.493509, 11.54338), tol = 5e-4, label = "pwmean 1 vs 0")
})

test_that("pwmean: cieffects, pveffects, and level(90) reporting options", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer) cieffects",
      "pwmean yield, over(fertilizer) pveffects",
      "pwmean yield, over(fertilizer) cimeans level(90)",
      'display "LVL=" r(level)'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 0.4869212, 6.758518), tol = 5e-4, label = "cieffects")
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 2.28, 0.024), tol = 5e-4, label = "pveffects")
  expect_equal(manual_num(res, "LVL"), 90, tolerance = 0)
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*10-10-10\\s+", c(41.36243, 1.124298, 39.5043, 43.22056), tol = 5e-5, label = "cimeans level(90)")
})

test_that("pwmean: stored e() and r() results (pp. 11-12)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer) effects mcompare(tukey)",
      'display "DF_R=" e(df_r)',
      'display "BAL=" e(balanced)',
      'display "CMD=" e(cmd)',
      'display "DEP=" e(depvar)',
      'display "OVER=" e(over)',
      'display "PROPS=" e(properties)',
      'display "TITLE=" e(title)',
      'display "CMDLINE=" e(cmdline)',
      'display "B_COLS=" colsof(e(b))',
      'display "V_ROWS=" rowsof(e(V))',
      'display "ERR_COLS=" colsof(e(error))',
      'display "BVS_COLS=" colsof(e(b_vs))',
      'display "VVS_ROWS=" rowsof(e(V_vs))',
      'display "ERRVS_COLS=" colsof(e(error_vs))',
      'display "LEVEL=" r(level)',
      'display "MC=" r(mcmethod_vs)',
      'display "MCT=" r(mctitle_vs)',
      'display "B1=" el(e(b),1,1)',
      'display "B4=" el(e(b),1,4)',
      'display "TAB_R=" rowsof(r(table))',
      'display "TABVS_R=" rowsof(r(table_vs))'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "DF_R"), 195, tolerance = 0)
  expect_equal(manual_num(res, "BAL"), 1, tolerance = 0)
  expect_identical(manual_tag(res, "CMD"), "pwmean")
  expect_identical(manual_tag(res, "DEP"), "yield")
  expect_identical(manual_tag(res, "OVER"), "fertilizer")
  expect_identical(manual_tag(res, "PROPS"), "b V")
  expect_equal(manual_num(res, "B_COLS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "V_ROWS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "ERR_COLS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "BVS_COLS"), 10, tolerance = 0)
  expect_equal(manual_num(res, "VVS_ROWS"), 10, tolerance = 0)
  expect_equal(manual_num(res, "ERRVS_COLS"), 10, tolerance = 0)
  expect_equal(manual_num(res, "LEVEL"), 95, tolerance = 0)
  expect_identical(manual_tag(res, "MC"), "tukey")
  expect_identical(manual_tag(res, "MCT"), "Tukey")
  expect_equal(manual_num(res, "B1"), 41.362429, tolerance = 1e-5)
  expect_equal(manual_num(res, "B4"), 46.285233, tolerance = 1e-5)

  # Currently missing/unset in Dodo:
  expect_identical(manual_tag(res, "TITLE"), "Pairwise comparisons of means with equal variances")
  expect_true(grepl("pwmean yield", manual_tag(res, "CMDLINE"), fixed = TRUE))
  expect_true(is.finite(manual_num(res, "TABVS_R")) && manual_num(res, "TABVS_R") >= 6)
})

test_that("pwmean: R oracle verifies means, SEs, Tukey HSD, and two-sample ttest", {
  y <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  expect_equal(nrow(y), 200)
  f <- factor(y$fertilizer)
  fit <- lm(yield ~ f - 1, data = y)
  means <- unname(coef(fit))
  expect_equal(means, c(41.36243, 44.98515, 41.85306, 46.28523, 40.12410), tolerance = 1e-5)
  mse <- sum(resid(fit)^2) / df.residual(fit)
  expect_equal(sqrt(mse / 40), 1.124298, tolerance = 1e-6)
  expect_equal(sqrt(2 * mse / 40), 1.589997, tolerance = 1e-6)
  # Tukey HSD p-value for 18-24-06 vs 10-10-10
  diff_41 <- means[4] - means[1]
  t_41 <- abs(diff_41) / sqrt(2 * mse / 40)
  expect_equal(ptukey(t_41 * sqrt(2), nmeans = 5, df = 195, lower.tail = FALSE), 0.019, tolerance = 1e-3)
  # Two-sample equal-variance t-test
  tt <- t.test(yield ~ irrigation, data = y, var.equal = TRUE)
  expect_equal(unname(tt$statistic), -12.9557, tolerance = 1e-4)
  expect_equal(unname(tt$parameter), 198, tolerance = 0)
})
