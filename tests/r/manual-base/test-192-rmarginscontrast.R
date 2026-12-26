# Stata 19 Base Reference Manual — marginscontrast
# https://www.stata.com/manuals/rmarginscontrast.pdf
#
# Example 1 (pp. 4-6):
#   use "margex.dta"
#   logistic outcome i.sex i.group
#   margins sex
#   margins r.sex
#   margins r.sex, contrast
#   margins sex group, contrast
#
# Example 2 (pp. 6-8):
#   logistic outcome agegroup##group
#   margins r.agegroup
#   margins r.agegroup, over(group)
#
# Example 3 (pp. 8-9): overjoint
#   margins r.agegroup, over(r.group)
#   margins r.agegroup, over(group) contrast(overjoint)
#
# Example 4 (pp. 9-11): marginswithin
#   margins agegroup, over(r.group) contrast(effects)
#   margins agegroup, over(r.group) contrast(marginswithin effects)
#
# Example 5 (pp. 12-13): at() and atjoint
#   margins r.agegroup, at(group=(1/3))
#   margins r.agegroup, at(group=(1/3)) contrast(atjoint)
#
# Example 6 (p. 13): atcontrast()
#   margins r.agegroup, at(group=(1/3)) contrast(atcontrast(r))
#
# Example 7 (pp. 14-16): ATE with margins vs teffects ra (nlsw88.dta)
#   use "nlsw88.dta"
#   poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)
#   margins r.union, vce(unconditional)
#   teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union)
#   teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union), pomeans
#
# Example 8 (pp. 17-18): ATET with subpop() vs teffects ra, atet
#   quietly poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)
#   margins r.union, subpop(union) vce(unconditional)
#   teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union), atet
#
# Example 9 (p. 19): Interventions involving multiple variables
#   quietly poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)
#   margins, at((asobserved) _all) at(grade=generate(grade+1) ttl_exp=generate(ttl_exp-1)) contrast(atcontrast(r._at))
#
# Stored results (p. 20):
#   r(k_terms), r(cmd)="contrast", r(cmd2)="margins", r(overall), r(L), r(chi2), r(p), r(df)
#   and e() equivalents with post.

test_that("marginscontrast Ex 1: basic contrasts after logistic", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins sex",
      "margins r.sex",
      "margins r.sex, contrast",
      "margins sex group, contrast"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # margins sex (p. 4)
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(0.1286796, 0.0111424, 11.55, 0.000, 0.106841, 0.1505182), tol = 1e-4, label = "ex1 margin Male")
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(0.1905087, 0.0089719, 21.23, 0.000, 0.1729241, 0.2080933), tol = 1e-4, label = "ex1 margin Female")

  # Both `margins r.sex` (p. 5) and `margins r.sex, contrast` (p. 5) must emit contrast tables
  contrast_hdrs <- grep("Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000", res$lines, perl = TRUE)
  expect_equal(length(contrast_hdrs), 3L, info = paste("Expected 3 contrast tables (r.sex, r.sex contrast, sex group contrast)\n", res$output))
  fem_vs_male <- grep("\\(Female vs Male\\)", res$lines, perl = TRUE)
  expect_equal(length(fem_vs_male), 2L, info = paste("Expected (Female vs Male) contrast twice (r.sex and r.sex, contrast)\n", res$output))

  expect_manual_row_approx(res, "^\\s*sex\\s+", c(1, 16.61, 0.0000), tol = 0.02, label = "ex1 wald sex")
  expect_manual_row_approx(res, "\\(Female vs Male\\)\\s+", c(0.0618291, 0.0151719, 0.0320927, 0.0915656), tol = 1e-4, label = "ex1 contrast Female vs Male")

  # margins sex group, contrast (p. 6)
  expect_manual_row_approx(res, "^\\s*group\\s+", c(2, 225.76, 0.0000), tol = 0.02, label = "ex1 wald group")
})

test_that("marginscontrast Ex 2a: logistic interaction and margins r.agegroup", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome agegroup##group",
      "margins r.agegroup"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # logistic header & odds ratios (p. 6)
  expect_manual_row_approx(res, "LR\\s+chi2\\(8\\)\\s*=\\s*", c(520.64), tol = 0.02, label = "ex2 LR chi2")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-1105.7504), tol = 1e-3, label = "ex2 ll")
  expect_manual_row_approx(res, "Pseudo\\s+R2\\s*=\\s*", c(0.1906), tol = 1e-4, label = "ex2 r2_p")
  expect_manual_row_approx(res, "^\\s*30[-–] ?39\\s+", c(3.54191, 2.226951, 2.01, 0.044, 1.032882, 12.14576), tol = 5e-4, label = "ex2 OR 30-39")
  expect_manual_row_approx(res, "^\\s*40\\+\\s+", c(16.23351, 9.611879, 4.71, 0.000, 5.086452, 51.80955), tol = 5e-4, label = "ex2 OR 40+")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0379747, 0.0223371, -5.56, 0.000, 0.0119897, 0.1202762), tol = 5e-4, label = "ex2 OR _cons")

  # margins r.agegroup (p. 7) — contrast operator without explicit contrast option
  expect_manual_output_match(res, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(1, 10.04, 0.0015), tol = 0.02, label = "ex2 wald 30-39")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+", c(1, 224.44, 0.0000), tol = 0.02, label = "ex2 wald 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(2, 238.21, 0.0000), tol = 0.02, label = "ex2 wald joint")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(0.044498, 0.0140448, 0.0169706, 0.0720253), tol = 1e-4, label = "ex2 contrast 30-39")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+", c(0.2059281, 0.0137455, 0.1789874, 0.2328688), tol = 1e-4, label = "ex2 contrast 40+")
})

test_that("marginscontrast Ex 2b: margins r.agegroup, over(group)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, over(group)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Over:\\s+group")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+1\\s+", c(1, 6.94, 0.0084), tol = 0.02, label = "ex2b wald 30-39 g1")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+2\\s+", c(1, 1.18, 0.2783), tol = 0.02, label = "ex2b wald 30-39 g2")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+3\\s+", c(1, 3.10, 0.0783), tol = 0.02, label = "ex2b wald 30-39 g3")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+1\\s+", c(1, 173.42, 0.0000), tol = 0.02, label = "ex2b wald 40+ g1")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+2\\s+", c(1, 57.77, 0.0000), tol = 0.02, label = "ex2b wald 40+ g2")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+3\\s+", c(1, 5.12, 0.0236), tol = 0.02, label = "ex2b wald 40+ g3")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(6, 266.84, 0.0000), tol = 0.02, label = "ex2b wald joint")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+1\\s+", c(0.0819713, 0.0311208, 0.0209757, 0.142967), tol = 1e-4, label = "ex2b c 30-39 g1")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+2\\s+", c(0.0166206, 0.0153309, -0.0134275, 0.0466686), tol = 1e-4, label = "ex2b c 30-39 g2")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+3\\s+", c(0.0243462, 0.0138291, -0.0027584, 0.0514507), tol = 1e-4, label = "ex2b c 30-39 g3")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+1\\s+", c(0.3447797, 0.0261811, 0.2934658, 0.3960937), tol = 1e-4, label = "ex2b c 40+ g1")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+2\\s+", c(0.1540882, 0.0202722, 0.1143554, 0.193821), tol = 1e-4, label = "ex2b c 40+ g2")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+3\\s+", c(0.0470319, 0.0207774, 0.006309, 0.0877548), tol = 1e-4, label = "ex2b c 40+ g3")
})

test_that("marginscontrast Ex 3a: margins r.agegroup, over(r.group)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, over(r.group)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Over:\\s+group")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(1, 3.55, 0.0596), tol = 0.02, label = "ex3a wald 2v1 30-39")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(1, 33.17, 0.0000), tol = 0.02, label = "ex3a wald 2v1 40+")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(1, 2.86, 0.0906), tol = 0.02, label = "ex3a wald 3v1 30-39")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(1, 79.36, 0.0000), tol = 0.02, label = "ex3a wald 3v1 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(4, 83.88, 0.0000), tol = 0.02, label = "ex3a wald joint")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(-0.0653508, 0.0346921, -0.133346, 0.0026445), tol = 1e-4, label = "ex3a c 2v1 30-39")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(-0.1906915, 0.0331121, -0.25559, -0.1257931), tol = 1e-4, label = "ex3a c 2v1 40+")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(-0.0576252, 0.0340551, -0.1243719, 0.0091216), tol = 1e-4, label = "ex3a c 3v1 30-39")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(-0.2977479, 0.0334237, -0.3632572, -0.2322386), tol = 1e-4, label = "ex3a c 3v1 40+")
})

test_that("marginscontrast Ex 3b: margins r.agegroup, over(group) contrast(overjoint)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, over(group) contrast(overjoint)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Over:\\s+group")
  expect_manual_row_approx(res, "\\(joint\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(2, 3.62, 0.1641), tol = 0.02, label = "ex3b wald 30-39")
  expect_manual_row_approx(res, "\\(joint\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(2, 79.45, 0.0000), tol = 0.02, label = "ex3b wald 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(4, 83.88, 0.0000), tol = 0.02, label = "ex3b wald joint")
})

test_that("marginscontrast Ex 4a: margins agegroup, over(r.group) contrast(effects)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins agegroup, over(r.group) contrast(effects)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(joint\\)\\s+", c(2, 33.94, 0.0000), tol = 0.02, label = "ex4a wald 2v1")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(joint\\)\\s+", c(2, 83.38, 0.0000), tol = 0.02, label = "ex4a wald 3v1")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(4, 83.88, 0.0000), tol = 0.02, label = "ex4a wald joint")
  expect_manual_row_approx(res, "-\\.0653508", c(0.0346921, -1.88, 0.060, -0.133346, 0.0026445), tol = 0.02, label = "ex4a eff 2v1 30-39")
  expect_manual_row_approx(res, "-\\.2977479", c(0.0334237, -8.91, 0.000, -0.3632572, -0.2322386), tol = 0.02, label = "ex4a eff 3v1 40+")
})

test_that("marginscontrast Ex 4b: margins agegroup, over(r.group) contrast(marginswithin effects)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins agegroup, over(r.group) contrast(marginswithin effects)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+20[-–] ?29\\s+", c(1, 0.06, 0.7991), tol = 0.02, label = "ex4b wald 2v1 20-29")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+30[-–] ?39\\s+", c(1, 7.55, 0.0060), tol = 0.02, label = "ex4b wald 2v1 30-39")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+40\\+\\s+", c(1, 68.39, 0.0000), tol = 0.02, label = "ex4b wald 2v1 40+")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+20[-–] ?29\\s+", c(1, 1.80, 0.1798), tol = 0.02, label = "ex4b wald 3v1 20-29")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+30[-–] ?39\\s+", c(1, 10.47, 0.0012), tol = 0.02, label = "ex4b wald 3v1 30-39")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+40\\+\\s+", c(1, 159.89, 0.0000), tol = 0.02, label = "ex4b wald 3v1 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(6, 186.87, 0.0000), tol = 0.02, label = "ex4b wald joint")
  expect_manual_row_approx(res, "20[-–] ?29\\s+-\\.0058686", c(0.0230533, -0.25, 0.799, -0.0510523, 0.039315), tol = 0.02, label = "ex4b eff 2v1 20-29")
  expect_manual_row_approx(res, "40\\+\\s+-\\.326247", c(0.0258009, -12.64, 0.000, -0.3768159, -0.2756781), tol = 0.02, label = "ex4b eff 3v1 40+")
})

test_that("marginscontrast Ex 5a: margins r.agegroup, at(group=(1/3))", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, at(group=(1/3))"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+adjusted\\s+predictions\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+1\\s+", c(1, 6.94, 0.0084), tol = 0.02, label = "ex5a wald 30-39 at1")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+2\\s+", c(1, 1.18, 0.2783), tol = 0.02, label = "ex5a wald 30-39 at2")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+3\\s+", c(1, 3.10, 0.0783), tol = 0.02, label = "ex5a wald 30-39 at3")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+1\\s+", c(1, 173.42, 0.0000), tol = 0.02, label = "ex5a wald 40+ at1")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+2\\s+", c(1, 57.77, 0.0000), tol = 0.02, label = "ex5a wald 40+ at2")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+3\\s+", c(1, 5.12, 0.0236), tol = 0.02, label = "ex5a wald 40+ at3")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(6, 266.84, 0.0000), tol = 0.02, label = "ex5a wald joint")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+1\\s+", c(0.0819713, 0.0311208, 0.0209757, 0.142967), tol = 1e-4, label = "ex5a c 30-39 at1")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+2\\s+", c(0.0166206, 0.0153309, -0.0134275, 0.0466686), tol = 1e-4, label = "ex5a c 30-39 at2")
  expect_manual_row_approx(res, "\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+3\\s+", c(0.0243462, 0.0138291, -0.0027584, 0.0514507), tol = 1e-4, label = "ex5a c 30-39 at3")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+1\\s+", c(0.3447797, 0.0261811, 0.2934658, 0.3960937), tol = 1e-4, label = "ex5a c 40+ at1")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+2\\s+", c(0.1540882, 0.0202722, 0.1143554, 0.193821), tol = 1e-4, label = "ex5a c 40+ at2")
  expect_manual_row_approx(res, "\\(40\\+ vs 20[-–] ?29\\)\\s+3\\s+", c(0.0470319, 0.0207774, 0.006309, 0.0877548), tol = 1e-4, label = "ex5a c 40+ at3")
})

test_that("marginscontrast Ex 5b: margins r.agegroup, at(group=(1/3)) contrast(atjoint)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, at(group=(1/3)) contrast(atjoint)"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+adjusted\\s+predictions\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_row_approx(res, "\\(joint\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(2, 3.62, 0.1641), tol = 0.02, label = "ex5b wald 30-39")
  expect_manual_row_approx(res, "\\(joint\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(2, 79.45, 0.0000), tol = 0.02, label = "ex5b wald 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(4, 83.88, 0.0000), tol = 0.02, label = "ex5b wald joint")
})

test_that("marginscontrast Ex 6: margins r.agegroup, at(group=(1/3)) contrast(atcontrast(r))", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome agegroup##group",
      "margins r.agegroup, at(group=(1/3)) contrast(atcontrast(r))"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+adjusted\\s+predictions\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(1, 3.55, 0.0596), tol = 0.02, label = "ex6 wald 2v1 30-39")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(1, 33.17, 0.0000), tol = 0.02, label = "ex6 wald 2v1 40+")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(1, 2.86, 0.0906), tol = 0.02, label = "ex6 wald 3v1 30-39")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(1, 79.36, 0.0000), tol = 0.02, label = "ex6 wald 3v1 40+")
  expect_manual_row_approx(res, "^\\s*Joint\\s+", c(4, 83.88, 0.0000), tol = 0.02, label = "ex6 wald joint")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(-0.0653508, 0.0346921, -0.133346, 0.0026445), tol = 1e-4, label = "ex6 c 2v1 30-39")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(-0.1906915, 0.0331121, -0.25559, -0.1257931), tol = 1e-4, label = "ex6 c 2v1 40+")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(30[-–] ?39 vs 20[-–] ?29\\)\\s+", c(-0.0576252, 0.0340551, -0.1243719, 0.0091216), tol = 1e-4, label = "ex6 c 3v1 30-39")
  expect_manual_row_approx(res, "\\(3 vs 1\\)\\s+\\(40\\+ vs 20[-–] ?29\\)\\s+", c(-0.2977479, 0.0334237, -0.3632572, -0.2322386), tol = 1e-4, label = "ex6 c 3v1 40+")
})

test_that("marginscontrast Ex 7: ATE with poisson, margins r.union, and teffects ra (nlsw88.dta)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)",
      "margins r.union, vce(unconditional)",
      "teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union)",
      "teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union), pomeans"
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # poisson header with vce(robust) (p. 15)
  expect_manual_row_approx(res, "Wald\\s+chi2\\(7\\)\\s*=\\s*", c(1047.11), tol = 0.05, label = "ex7 Wald chi2")
  expect_manual_row_approx(res, "Log\\s+pseudolikelihood\\s*=\\s*", c(-4770.7693), tol = 1e-3, label = "ex7 log pseudolike")
  expect_manual_row_approx(res, "Pseudo\\s+R2\\s*=\\s*", c(0.1195), tol = 1e-4, label = "ex7 r2_p")
  expect_manual_output_match(res, "^\\s*Robust\\s*$")

  # poisson coefficients & robust SEs (p. 15)
  expect_manual_row_approx(res, "^\\s*Union\\s+", c(0.8638376, 0.168233, 5.13, 0.000, 0.534107, 1.193568), tol = 1e-4, label = "ex7 Union")
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0895252, 0.0056874, 15.74, 0.000, 0.0783782, 0.1006722), tol = 1e-4, label = "ex7 grade")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0805737, 0.0114534, 7.03, 0.000, 0.0581255, 0.103022), tol = 1e-4, label = "ex7 ttl_exp")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.017488, 0.0893602, 0.20, 0.845, -0.1576547, 0.1926308), tol = 1e-4, label = "ex7 _cons")

  # margins r.union, vce(unconditional) (p. 15)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+1,876")
  expect_manual_output_match(res, "^\\s*Unconditional\\s*$")
  expect_manual_row_approx(res, "^\\s*union\\s+", c(1, 26.22, 0.0000), tol = 0.02, label = "ex7 wald union")
  expect_manual_row_approx(res, "\\(Union vs Nonunion\\)\\s+", c(1.004119, 0.1960944, 0.6197815, 1.388457), tol = 1e-4, label = "ex7 ATE contrast")

  # teffects ra (p. 16)
  expect_manual_row_approx(res, "ATE:r1vs0\\.union\\s*\\|\\s*", c(1.004119, 0.1960421), tol = 1e-4, label = "ex7 teffects ATE")
  expect_manual_row_approx(res, "POmean:0\\.union\\s*\\|\\s*", c(7.346493, 0.1096182), tol = 1e-4, label = "ex7 teffects POmean 0")

  # teffects ra, pomeans (p. 16)
  expect_manual_row_approx(res, "POmeans:0\\.union\\s*\\|\\s*", c(7.346493, 0.1096182), tol = 1e-4, label = "ex7 pomeans 0")
  expect_manual_row_approx(res, "POmeans:1\\.union\\s*\\|\\s*", c(8.350612, 0.1757346), tol = 1e-4, label = "ex7 pomeans 1")
})

test_that("marginscontrast Ex 8: ATET with subpop(union) and teffects ra, atet (nlsw88.dta)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "quietly poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)",
      "margins r.union, subpop(union) vce(unconditional)",
      "teffects ra (wage c.grade c.ttl_exp##c.ttl_exp, poisson) (union), atet"
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Subpop\\.\\s+no\\.\\s+obs\\s+=\\s+460")
  expect_manual_row_approx(res, "^\\s*union\\s+", c(1, 18.86, 0.0000), tol = 0.02, label = "ex8 wald union")
  expect_manual_row_approx(res, "\\(Union vs Nonunion\\)\\s+", c(0.901419, 0.2075863, 0.4945574, 1.308281), tol = 1e-4, label = "ex8 ATET contrast")
  expect_manual_row_approx(res, "ATET:r1vs0\\.union\\s*\\|\\s*", c(0.901419, 0.2075309), tol = 1e-4, label = "ex8 teffects ATET")
  expect_manual_row_approx(res, "POmean:0\\.union\\s*\\|\\s*", c(7.776417, 0.162121), tol = 1e-4, label = "ex8 teffects POmean 0")
})

test_that("marginscontrast Ex 9: multivariable intervention with at(generate())", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "quietly poisson wage i.union##(c.grade c.ttl_exp##c.ttl_exp), vce(robust)",
      "margins, at((asobserved) _all) at(grade=generate(grade+1) ttl_exp=generate(ttl_exp-1)) contrast(atcontrast(r._at))"
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+1,876")
  expect_manual_output_match(res, "1\\._at:\\s+\\(asobserved\\)")
  expect_manual_row_approx(res, "^\\s*_at\\s+", c(1, 58.53, 0.0000), tol = 0.05, label = "ex9 wald _at")
  expect_manual_row_approx(res, "\\(2 vs 1\\)\\s+", c(0.3390392, 0.0443161, 0.2521813, 0.4258971), tol = 1e-4, label = "ex9 contrast 2 vs 1")
})

test_that("marginscontrast stored results: r() and e() with post (p. 20)", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "quietly logistic outcome i.sex i.group",
      "margins r.sex, contrast",
      'display "RCMD=" r(cmd)',
      'display "RCMD2=" r(cmd2)',
      'display "RKTERMS=" r(k_terms)',
      'display "RCHI2=" el(r(chi2),1,1)',
      'display "RP=" el(r(p),1,1)',
      'display "RDF=" el(r(df),1,1)',
      'display "RLR=" rowsof(r(L))',
      'display "RLC=" colsof(r(L))',
      "margins r.sex, contrast post",
      'display "ECMD=" e(cmd)',
      'display "ECMD2=" e(cmd2)',
      'display "EKTERMS=" e(k_terms)',
      'display "ECHI2=" el(e(chi2),1,1)',
      'display "EP=" el(e(p),1,1)',
      'display "EDF=" el(e(df),1,1)'
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "RCMD"), "contrast")
  expect_identical(manual_tag(res, "RCMD2"), "margins")
  expect_equal(manual_num(res, "RKTERMS"), 1)
  expect_equal(manual_num(res, "RCHI2"), 16.61, tolerance = 0.02)
  expect_lt(manual_num(res, "RP"), 1e-4)
  expect_equal(manual_num(res, "RDF"), 1)
  expect_true(is.finite(manual_num(res, "RLR")) && manual_num(res, "RLR") >= 1)
  expect_true(is.finite(manual_num(res, "RLC")) && manual_num(res, "RLC") >= 2)
  expect_identical(manual_tag(res, "ECMD"), "contrast")
  expect_identical(manual_tag(res, "ECMD2"), "margins")
  expect_equal(manual_num(res, "EKTERMS"), 1)
  expect_equal(manual_num(res, "ECHI2"), 16.61, tolerance = 0.02)
  expect_lt(manual_num(res, "EP"), 1e-4)
  expect_equal(manual_num(res, "EDF"), 1)
})
