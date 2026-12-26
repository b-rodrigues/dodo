# Stata 19 Base Reference Manual — nptrend
# https://www.stata.com/manuals/rnptrend.pdf
#
# Example 1: Cochran-Armitage test (migraine.dta)
#   use "migraine.dta", clear
#   tabulate dose relief, row nokey
#   nptrend relief, group(dose) carmitage
#   nptrend relief, group(dose) carmitage exact
#   nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))
#
# Example 2: Cochran-Armitage test with scoregroup() (migraine.dta)
#   egen idose = group(dose)
#   tabulate idose
#   nptrend relief, group(idose) carmitage scoregroup(1 4 9 16)
#   generate dose2 = dose^2
#   logit relief dose dose2
#
# Example 3: Jonckheere-Terpstra test (sg.dta)
#   use "sg.dta", clear
#   list, separator(6)
#   nptrend exposure, group(group) jterpstra
#   set seed 1234
#   nptrend exposure, group(group) jterpstra exact
#   -- Skipped (user pressed Break, r(1); 1.42e+12 permutations):
#      nptrend exposure, group(group) jterpstra exact(enumerate, dots(1000))
#   set seed 25
#   generate r = runiform()
#   sort r
#   keep in 1/16
#   tabulate group
#   nptrend exposure, group(group) jterpstra exact(enumerate, dots(1000))
#
# Example 4: Linear-by-linear trend test (sg.dta)
#   use "sg.dta", clear
#   nptrend exposure, group(group) linear
#   nptrend exposure, group(group) linear exact(montecarlo, reps(100000) dots(1000) rseed(1234))
#
# Example 5: Cuzick's test (sg.dta)
#   use "sg.dta", clear
#   nptrend exposure, group(group) cuzick exact(montecarlo, reps(100000) dots(1000) rseed(1234))

test_that("nptrend: Example 1 Cochran-Armitage asymptotic output and r()", {
  res <- run_manual_example(
    c(
      'use "migraine.dta", clear',
      "tabulate dose relief, row nokey",
      "nptrend relief, group(dose) carmitage",
      'display "R_N=" r(N)',
      'display "R_NG=" r(n_groups)',
      'display "R_NRL=" r(n_rsp_levels)',
      'display "R_BETA=" %12.7f r(beta)',
      'display "R_T=" %12.7f r(T)',
      'display "R_SE=" %12.7f r(se)',
      'display "R_Z=" %12.6f r(z)',
      'display "R_P=" %12.6f r(p)',
      'display "R_PL=" %12.6f r(p_l)',
      'display "R_PU=" %12.6f r(p_u)',
      'display "R_CHI2DEP=" %12.6f r(chi2_depart)',
      'display "R_DFDEP=" r(df_depart)',
      'display "R_PDEP=" %12.6f r(p_depart)',
      'display "R_TEST=" r(test)',
      'display "R_GROUP=" r(group)',
      'display "RT_R=" rowsof(r(table))'
    ),
    data = c("migraine")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate dose relief, row nokey
  expect_manual_row_approx(res, "^\\s*10\\s+", c(80, 120, 200), tol = 0, label = "tab 10")
  expect_manual_row_approx(res, "^\\s*20\\s+", c(92, 108, 200), tol = 0, label = "tab 20")
  expect_manual_row_approx(res, "^\\s*30\\s+", c(83, 117, 200), tol = 0, label = "tab 30")
  expect_manual_row_approx(res, "^\\s*40\\s+", c(63, 137, 200), tol = 0, label = "tab 40")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(318, 482, 800), tol = 0, label = "tab total")

  # Header & group table
  expect_manual_output_match(res, "Cochran-\\s*Armitage\\s+test\\s+for\\s+trend")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+800")
  expect_manual_output_match(res, "Number\\s+of\\s+groups\\s+=\\s+4")
  expect_manual_output_match(res, "Number\\s+of\\s+response\\s+levels\\s+=\\s+2")
  expect_manual_row_approx(res, "^\\s*10\\s+10\\s+", c(0.6, 200), tol = c(1e-6, 0), label = "grp 10")
  expect_manual_row_approx(res, "^\\s*20\\s+20\\s+", c(0.54, 200), tol = c(1e-6, 0), label = "grp 20")
  expect_manual_row_approx(res, "^\\s*30\\s+30\\s+", c(0.585, 200), tol = c(1e-6, 0), label = "grp 30")
  expect_manual_row_approx(res, "^\\s*40\\s+40\\s+", c(0.685, 200), tol = c(1e-6, 0), label = "grp 40")

  # Printed statistics
  expect_manual_output_match(res, "Statistic\\s+=\\s+\\.003")
  expect_manual_output_match(res, "Std\\. err\\.\\s+=\\s+\\.0015476")
  expect_manual_output_match(res, "z\\s+=\\s+1\\.939")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0526")
  expect_manual_output_match(res, "Test\\s+of\\s+departure\\s+from\\s+trend:")
  expect_manual_output_match(res, "chi2\\(2\\)\\s+=\\s+5\\.45")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0656")

  # Stored r() results per Stata 19 manual
  expect_equal(manual_num(res, "R_N"), 800)
  expect_equal(manual_num(res, "R_NG"), 4)
  expect_equal(manual_num(res, "R_NRL"), 2)
  expect_equal(manual_num(res, "R_BETA"), 0.003, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_T"), 0.003, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SE"), 0.0015476, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_Z"), 1.939, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.0526, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_PL"), 1 - 0.0526 / 2, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_PU"), 0.0526 / 2, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_CHI2DEP"), 5.45, tolerance = 1e-2)
  expect_equal(manual_num(res, "R_DFDEP"), 2)
  expect_equal(manual_num(res, "R_PDEP"), 0.0656, tolerance = 1e-4)
  expect_identical(manual_tag(res, "R_TEST"), "carmitage")
  expect_identical(manual_tag(res, "R_GROUP"), "dose")
  expect_equal(manual_num(res, "RT_R"), 4)
})

test_that("nptrend: Example 1 Cochran-Armitage exact Monte Carlo", {
  res <- run_manual_example(
    c(
      'use "migraine.dta", clear',
      "nptrend relief, group(dose) carmitage exact",
      'display "EX1_NPERM=" r(n_perm)',
      'display "EX1_EXACT=" r(exact)',
      'display "EX1_PEX=" %10.4f r(p_exact)',
      "nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))",
      'display "EX2_NPERM=" r(n_perm)',
      'display "EX2_NREPS=" r(n_reps)',
      'display "EX2_PEX=" %10.4f r(p_exact)',
      'display "EX2_PLEX=" %10.4f r(p_l_exact)',
      'display "EX2_PUEX=" %10.4f r(p_u_exact)',
      'display "EX2_RNG=" strlen(r(rngstate))'
    ),
    data = c("migraine")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Statistic\\s+=\\s+\\.003")
  expect_manual_output_match(res, "Std\\. err\\.\\s+=\\s+\\.0015476")
  expect_manual_output_match(res, "z\\s+=\\s+1\\.939")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0526")
  expect_manual_output_match(res, "chi2\\(2\\)\\s+=\\s+5\\.45")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0656")

  # Default exact (10,000 MC permutations): manual prints 0.0576 without setting seed.
  # Allow modest MC slack (~0.015) for PRNG differences across engines.
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0576), tol = 0.015, label = "default MC exact prob")
  expect_manual_output_match(res, "\\(10,000 Monte Carlo permutations\\)")

  # exact(montecarlo, show reps(100000) dots(1000) rseed(1234)):
  # MC slack ~7*SE (SE ~ 0.0005-0.0007 at reps=100,000) for PRNG differences.
  expect_manual_output_match(res, "Monte Carlo permutation results")
  expect_manual_output_match(res, "Permutation variable:\\s+relief")
  expect_manual_row_approx(
    res, "^\\s*_pm_1\\s+\\.003\\s+lower\\s+",
    c(97435, 100000, 0.9744, 0.0005, 0.9734, 0.9753),
    tol = c(500, 0, 0.005, 0.001, 0.005, 0.005), label = "MC lower"
  )
  expect_manual_row_approx(
    res, "^\\s*upper\\s+",
    c(2959, 100000, 0.0296, 0.0005, 0.0285, 0.0307),
    tol = c(500, 0, 0.005, 0.001, 0.005, 0.005), label = "MC upper"
  )
  expect_manual_row_approx(
    res, "^\\s*two-sided\\s+",
    c(0.0592, 0.0007, 0.0577, 0.0606),
    tol = c(0.005, 0.001, 0.005, 0.005), label = "MC two-sided"
  )
  expect_manual_output_match(res, "\\(100,000 Monte Carlo permutations\\)")
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0592), tol = 0.005, label = "MC exact prob")

  # Stored r() results per Stata 19 manual
  expect_equal(manual_num(res, "EX1_NPERM"), 10000)
  expect_identical(manual_tag(res, "EX1_EXACT"), "montecarlo")
  expect_equal(manual_num(res, "EX1_PEX"), 0.0576, tolerance = 0.015)
  expect_equal(manual_num(res, "EX2_NPERM"), 100000)
  expect_equal(manual_num(res, "EX2_NREPS"), 100000)
  expect_equal(manual_num(res, "EX2_PEX"), 0.0592, tolerance = 0.005)
  expect_equal(manual_num(res, "EX2_PLEX"), 0.9744, tolerance = 0.005)
  expect_equal(manual_num(res, "EX2_PUEX"), 0.0296, tolerance = 0.005)
  expect_gt(manual_num(res, "EX2_RNG"), 0)
})

test_that("nptrend: Example 2 scoregroup() quadratic trend and logit comparison", {
  res <- run_manual_example(
    c(
      'use "migraine.dta", clear',
      "egen idose = group(dose)",
      "tabulate idose",
      "nptrend relief, group(idose) carmitage scoregroup(1 4 9 16)",
      'display "R_T=" %12.7f r(T)',
      'display "R_SE=" %12.7f r(se)',
      'display "R_Z=" %12.6f r(z)',
      'display "R_P=" %12.6f r(p)',
      'display "R_CHI2DEP=" %12.6f r(chi2_depart)',
      'display "R_PDEP=" %12.6f r(p_depart)',
      "generate dose2 = dose^2",
      "logit relief dose dose2"
    ),
    data = c("migraine")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate idose
  for (g in 1:4) {
    expect_manual_row_approx(
      res, paste0("^\\s*", g, "\\s+"),
      c(200, 25.00, 25.00 * g),
      tol = c(0, 1e-2, 1e-2), label = paste("tab idose", g)
    )
  }

  # nptrend with scoregroup(1 4 9 16)
  expect_manual_output_match(res, "Cochran-\\s*Armitage\\s+test\\s+for\\s+trend")
  expect_manual_row_approx(res, "^\\s*1\\s+1\\s+", c(0.6, 200), tol = c(1e-6, 0), label = "sg 1")
  expect_manual_row_approx(res, "^\\s*2\\s+4\\s+", c(0.54, 200), tol = c(1e-6, 0), label = "sg 2")
  expect_manual_row_approx(res, "^\\s*3\\s+9\\s+", c(0.585, 200), tol = c(1e-6, 0), label = "sg 3")
  expect_manual_row_approx(res, "^\\s*4\\s+16\\s+", c(0.685, 200), tol = c(1e-6, 0), label = "sg 4")
  expect_manual_output_match(res, "Statistic\\s+=\\s+\\.0070543")
  expect_manual_output_match(res, "Std\\. err\\.\\s+=\\s+\\.0030468")
  expect_manual_output_match(res, "z\\s+=\\s+2\\.315")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0206")
  expect_manual_output_match(res, "chi2\\(2\\)\\s+=\\s+3\\.85")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.1462")

  expect_equal(manual_num(res, "R_T"), 0.0070543, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SE"), 0.0030468, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_Z"), 2.315, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.0206, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_CHI2DEP"), 3.85, tolerance = 1e-2)
  expect_equal(manual_num(res, "R_PDEP"), 0.1462, tolerance = 1e-4)

  # logit relief dose dose2
  expect_manual_output_match(res, "Logistic regression\\s+Number of obs\\s+=\\s+800")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s+=\\s+9\\.25")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0098")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-532\\.96346\\s+Pseudo R2\\s+=\\s+0\\.0086")
  expect_manual_row_approx(
    res, "^\\s*dose\\s+",
    c(-0.0720094, 0.0367396, -1.96, 0.050, -0.1440177, -1.19e-06),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-7), label = "logit dose"
  )
  expect_manual_row_approx(
    res, "^\\s*dose2\\s+",
    c(0.0017005, 0.0007276, 2.34, 0.019, 0.0002744, 0.0031266),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "logit dose2"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.946503, 0.4021702, 2.35, 0.019, 0.1582638, 1.734742),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-6, 1e-5), label = "logit _cons"
  )
})

test_that("nptrend: Example 3 Jonckheere-Terpstra asymptotic and MC exact", {
  res <- run_manual_example(
    c(
      'use "sg.dta", clear',
      "list, separator(6)",
      "nptrend exposure, group(group) jterpstra",
      'display "R_N=" r(N)',
      'display "R_NG=" r(n_groups)',
      'display "R_NRL=" r(n_rsp_levels)',
      'display "R_T=" %12.4f r(T)',
      'display "R_SE=" %12.5f r(se)',
      'display "R_Z=" %12.3f r(z)',
      'display "R_P=" %12.4f r(p)',
      'display "R_TEST=" r(test)',
      "set seed 1234",
      "nptrend exposure, group(group) jterpstra exact",
      'display "EX_PEX=" %10.4f r(p_exact)',
      'display "EX_NPERM=" r(n_perm)'
    ),
    data = c("sg")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list check
  expect_manual_output_match(res, "1\\.\\s+< 25%\\s+1\\.4")
  expect_manual_output_match(res, "32\\.\\s+> 35%\\s+13\\.5")

  # Jonckheere-Terpstra header & group table
  expect_manual_output_match(res, "Jonckheere-\\s*Terpstra\\s+test\\s+for\\s+trend")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+32")
  expect_manual_output_match(res, "Number\\s+of\\s+groups\\s+=\\s+3")
  expect_manual_output_match(res, "Number\\s+of\\s+response\\s+levels\\s+=\\s+23")
  expect_manual_row_approx(res, "^\\s*< 25%\\s+1\\s+", c(1.766667, 6), tol = c(1e-5, 0), label = "jt <25")
  expect_manual_row_approx(res, "^\\s*25% to 35%\\s+2\\s+", c(2.311111, 18), tol = c(1e-5, 0), label = "jt 25-35")
  expect_manual_row_approx(res, "^\\s*> 35%\\s+3\\s+", c(4.85, 8), tol = c(1e-5, 0), label = "jt >35")

  # Exact manual statistics (T = sum(C - D) = 82, SE = 54.80056, z = 1.496, p = 0.1346)
  expect_manual_row_approx(res, "Statistic\\s+=\\s*", c(82), tol = 1e-4, label = "jt T")
  expect_manual_row_approx(res, "Std\\. err\\.\\s+=\\s*", c(54.80056), tol = 1e-4, label = "jt SE")
  expect_manual_row_approx(res, "^\\s*z\\s+=\\s*", c(1.496), tol = 1e-3, label = "jt z")
  expect_manual_row_approx(res, "Prob > \\|z\\|\\s+=\\s*", c(0.1346), tol = 1e-4, label = "jt p")

  # MC exact (10,000 reps): allow modest slack (~0.02) for PRNG differences
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.1378), tol = 0.02, label = "jt MC exact prob")
  expect_manual_output_match(res, "\\(10,000 Monte Carlo permutations\\)")

  # Stored r() results per Stata 19 manual
  expect_equal(manual_num(res, "R_N"), 32)
  expect_equal(manual_num(res, "R_NG"), 3)
  expect_equal(manual_num(res, "R_NRL"), 23)
  expect_equal(manual_num(res, "R_T"), 82, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_SE"), 54.80056, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_Z"), 1.496, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.1346, tolerance = 1e-4)
  expect_identical(manual_tag(res, "R_TEST"), "jterpstra")
  expect_equal(manual_num(res, "EX_PEX"), 0.1378, tolerance = 0.02)
  expect_equal(manual_num(res, "EX_NPERM"), 10000)
})

test_that("nptrend: Example 3 Jonckheere-Terpstra exact(enumerate) on 16-obs subsample", {
  # Note: the full N=32 exact(enumerate) example (1.42e+12 permutations, user Break r(1))
  # is intentionally skipped.
  res <- run_manual_example(
    c(
      'use "sg.dta", clear',
      "set seed 25",
      "generate r = runiform()",
      "sort r",
      "keep in 1/16",
      "tabulate group",
      "nptrend exposure, group(group) jterpstra exact(enumerate, dots(1000))",
      'display "R_T=" %12.4f r(T)',
      'display "R_SE=" %12.5f r(se)',
      'display "R_Z=" %12.3f r(z)',
      'display "R_P=" %12.4f r(p)',
      'display "R_PEX=" %12.4f r(p_exact)',
      'display "R_NPERM=" r(n_perm)',
      'display "R_EXACT=" r(exact)'
    ),
    data = c("sg")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Subsample tabulation (2, 9, 5)
  expect_manual_row_approx(res, "^\\s*< 25%\\s+", c(2, 12.50, 12.50), tol = c(0, 1e-2, 1e-2), label = "sub <25")
  expect_manual_row_approx(res, "^\\s*25% to 35%\\s+", c(9, 56.25, 68.75), tol = c(0, 1e-2, 1e-2), label = "sub 25-35")
  expect_manual_row_approx(res, "^\\s*> 35%\\s+", c(5, 31.25, 100.00), tol = c(0, 1e-2, 1e-2), label = "sub >35")

  # Exact manual output for the 16-obs enumerated JT test
  expect_manual_output_match(res, "\\(enumerating all 240,240 possible permutations\\)")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+16")
  expect_manual_output_match(res, "Number\\s+of\\s+response\\s+levels\\s+=\\s+15")
  expect_manual_row_approx(res, "^\\s*< 25%\\s+1\\s+", c(1.5, 2), tol = c(1e-5, 0), label = "sub grp <25")
  expect_manual_row_approx(res, "^\\s*25% to 35%\\s+2\\s+", c(2.377778, 9), tol = c(1e-5, 0), label = "sub grp 25-35")
  expect_manual_row_approx(res, "^\\s*> 35%\\s+3\\s+", c(6.92, 5), tol = c(1e-5, 0), label = "sub grp >35")
  expect_manual_row_approx(res, "Statistic\\s+=\\s*", c(49), tol = 1e-4, label = "sub jt T")
  expect_manual_row_approx(res, "Std\\. err\\.\\s+=\\s*", c(19.57188), tol = 1e-4, label = "sub jt SE")
  expect_manual_row_approx(res, "^\\s*z\\s+=\\s*", c(2.504), tol = 1e-3, label = "sub jt z")
  expect_manual_row_approx(res, "Prob > \\|z\\|\\s+=\\s*", c(0.0123), tol = 1e-4, label = "sub jt p")
  expect_manual_output_match(res, "Exact prob\\s+=\\s+0\\.0103 \\(enumerated all 240,240 permutations\\)")

  expect_equal(manual_num(res, "R_T"), 49, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_SE"), 19.57188, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_Z"), 2.504, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.0123, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_PEX"), 0.0103, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_NPERM"), 240240)
  expect_identical(manual_tag(res, "R_EXACT"), "enumerate")
})

test_that("nptrend: Example 4 linear-by-linear trend test and MC exact", {
  res <- run_manual_example(
    c(
      'use "sg.dta", clear',
      "nptrend exposure, group(group) linear",
      'display "R_T=" %12.7f r(T)',
      'display "R_SE=" %12.7f r(se)',
      'display "R_Z=" %12.3f r(z)',
      'display "R_P=" %12.4f r(p)',
      'display "R_TEST=" r(test)',
      "nptrend exposure, group(group) linear exact(montecarlo, reps(100000) dots(1000) rseed(1234))",
      'display "EX_PEX=" %10.4f r(p_exact)',
      'display "EX_NPERM=" r(n_perm)'
    ),
    data = c("sg")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Linear-by-linear\\s+test\\s+for\\s+trend")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+32")
  expect_manual_output_match(res, "Number\\s+of\\s+groups\\s+=\\s+3")
  expect_manual_output_match(res, "Number\\s+of\\s+response\\s+levels\\s+=\\s+23")
  expect_manual_row_approx(res, "^\\s*< 25%\\s+1\\s+", c(1.766667, 6), tol = c(1e-5, 0), label = "lin <25")
  expect_manual_row_approx(res, "^\\s*25% to 35%\\s+2\\s+", c(2.311111, 18), tol = c(1e-5, 0), label = "lin 25-35")
  expect_manual_row_approx(res, "^\\s*> 35%\\s+3\\s+", c(4.85, 8), tol = c(1e-5, 0), label = "lin >35")

  # Manual divides by N: T = .7035156, SE = .3063377, z = 2.297, p = 0.0216
  expect_manual_row_approx(res, "Statistic\\s+=\\s*", c(0.7035156), tol = 1e-6, label = "lin T")
  expect_manual_row_approx(res, "Std\\. err\\.\\s+=\\s*", c(0.3063377), tol = 1e-6, label = "lin SE")
  expect_manual_row_approx(res, "^\\s*z\\s+=\\s*", c(2.297), tol = 1e-3, label = "lin z")
  expect_manual_row_approx(res, "Prob > \\|z\\|\\s+=\\s*", c(0.0216), tol = 1e-4, label = "lin p")

  # MC exact (100,000 reps): modest slack for PRNG differences
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0146), tol = 0.005, label = "lin MC exact prob")
  expect_manual_output_match(res, "\\(100,000 Monte Carlo permutations\\)")

  expect_equal(manual_num(res, "R_T"), 0.7035156, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SE"), 0.3063377, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_Z"), 2.297, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.0216, tolerance = 1e-4)
  expect_identical(manual_tag(res, "R_TEST"), "linear")
  expect_equal(manual_num(res, "EX_PEX"), 0.0146, tolerance = 0.005)
  expect_equal(manual_num(res, "EX_NPERM"), 100000)
})

test_that("nptrend: Example 5 Cuzick test with rank scores and MC exact", {
  res <- run_manual_example(
    c(
      'use "sg.dta", clear',
      "nptrend exposure, group(group) cuzick exact(montecarlo, reps(100000) dots(1000) rseed(1234))",
      'display "R_T=" %12.5f r(T)',
      'display "R_SE=" %12.6f r(se)',
      'display "R_Z=" %12.3f r(z)',
      'display "R_P=" %12.4f r(p)',
      'display "R_PEX=" %10.4f r(p_exact)',
      'display "R_NPERM=" r(n_perm)',
      'display "R_TEST=" r(test)'
    ),
    data = c("sg")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Cuzick['’]s\\s+test\\s+with\\s+rank\\s+scores")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+32")
  expect_manual_output_match(res, "Number\\s+of\\s+groups\\s+=\\s+3")
  expect_manual_output_match(res, "Number\\s+of\\s+response\\s+levels\\s+=\\s+23")
  # Manual prints mean original response scores (not mean ranks) in the summary table
  expect_manual_row_approx(res, "^\\s*< 25%\\s+1\\s+", c(1.766667, 6), tol = c(1e-5, 0), label = "cuz <25")
  expect_manual_row_approx(res, "^\\s*25% to 35%\\s+2\\s+", c(2.311111, 18), tol = c(1e-5, 0), label = "cuz 25-35")
  expect_manual_row_approx(res, "^\\s*> 35%\\s+3\\s+", c(4.85, 8), tol = c(1e-5, 0), label = "cuz >35")

  # Manual divides by N: T = 1.65625, SE = 1.090461, z = 1.519, p = 0.1288
  expect_manual_row_approx(res, "Statistic\\s+=\\s*", c(1.65625), tol = 1e-5, label = "cuz T")
  expect_manual_row_approx(res, "Std\\. err\\.\\s+=\\s*", c(1.090461), tol = 1e-5, label = "cuz SE")
  expect_manual_row_approx(res, "^\\s*z\\s+=\\s*", c(1.519), tol = 1e-3, label = "cuz z")
  expect_manual_row_approx(res, "Prob > \\|z\\|\\s+=\\s*", c(0.1288), tol = 1e-4, label = "cuz p")

  # MC exact (100,000 reps): modest slack for PRNG differences
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.1322), tol = 0.006, label = "cuz MC exact prob")
  expect_manual_output_match(res, "\\(100,000 Monte Carlo permutations\\)")

  expect_equal(manual_num(res, "R_T"), 1.65625, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_SE"), 1.090461, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_Z"), 1.519, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P"), 0.1288, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_PEX"), 0.1322, tolerance = 0.006)
  expect_equal(manual_num(res, "R_NPERM"), 100000)
  expect_identical(manual_tag(res, "R_TEST"), "cuzick")
})
