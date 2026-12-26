# Stata 19 Base Reference Manual — swilk / sfrancia
# https://www.stata.com/manuals/rswilk.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (auto.dta, p. 3):
#     use "auto.dta"
#     swilk mpg trunk
#     sfrancia mpg trunk
#   Example 2 (cancer.dta, p. 4):
#     use "cancer.dta"
#     generate lnstudytime = ln(studytime)
#     swilk lnstudytime
#   Example 3 (cancer.dta, p. 4):
#     lnskew0 lnstudytimek = studytime, level(95)
#     swilk lnstudytimek, lnnormal
#   Stored results (p. 4): r(N), r(W), r(V), r(z), r(p)
#   Documented options (pp. 2-3): generate(), boxcox, noties

test_that("swilk Ex 1a: Shapiro-Wilk test on mpg and trunk (auto.dta, p. 3)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "swilk mpg trunk",
      'display "R_N=" r(N)',
      'display "R_W=" r(W)',
      'display "R_V=" r(V)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Shapiro-\\s*Wilk W test for normal data")
  expect_manual_output_match(res, "Variable\\s*\\|?\\s*Obs\\s+W\\s+V\\s+z\\s+Prob>z")
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|?\\s*",
    c(74, 0.94821, 3.335, 2.627, 0.00430),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "swilk mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*trunk\\s*\\|?\\s*",
    c(74, 0.97921, 1.339, 0.637, 0.26215),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "swilk trunk"
  )

  # Stored results (p. 4) reflect the last variable tested (trunk)
  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_W"), 0.97921, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_V"), 1.339, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_Z"), 0.637, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P"), 0.26215, tolerance = 5e-6)
})

test_that("swilk Ex 1b: Shapiro-Francia test on mpg and trunk (auto.dta, p. 3)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sfrancia mpg trunk",
      'display "R_N=" r(N)',
      'display "R_W=" r(W)',
      'display "R_V=" r(V)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Shapiro-\\s*Francia W' test for normal data")
  expect_manual_output_match(res, "Variable\\s*\\|?\\s*Obs\\s+W'\\s+V'\\s+z\\s+Prob>z")
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|?\\s*",
    c(74, 0.94872, 3.650, 2.510, 0.00604),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "sfrancia mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*trunk\\s*\\|?\\s*",
    c(74, 0.98446, 1.106, 0.195, 0.42271),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "sfrancia trunk"
  )

  # Stored results (p. 4) reflect the last variable tested (trunk)
  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_W"), 0.98446, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_V"), 1.106, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_Z"), 0.195, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P"), 0.42271, tolerance = 5e-6)
})

test_that("swilk Ex 2: lognormal test via ln(studytime) (cancer.dta, p. 4)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      "generate lnstudytime = ln(studytime)",
      "swilk lnstudytime",
      'display "R_N=" r(N)',
      'display "R_W=" r(W)',
      'display "R_V=" r(V)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Shapiro-\\s*Wilk W test for normal data")
  expect_manual_output_match(res, "Variable\\s*\\|?\\s*Obs\\s+W\\s+V\\s+z\\s+Prob>z")
  expect_manual_row_approx(
    res, "^\\s*lnstudytime\\s*\\|?\\s*",
    c(48, 0.92731, 3.311, 2.547, 0.00543),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "swilk lnstudytime"
  )

  expect_equal(manual_num(res, "R_N"), 48)
  expect_equal(manual_num(res, "R_W"), 0.92731, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_V"), 3.311, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_Z"), 2.547, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P"), 0.00543, tolerance = 5e-6)
})

test_that("swilk Ex 3: lnskew0 + swilk, lnnormal (cancer.dta, p. 4)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      "lnskew0 lnstudytimek = studytime, level(95)",
      "swilk lnstudytimek, lnnormal",
      'display "R_N=" r(N)',
      'display "R_W=" r(W)',
      'display "R_V=" r(V)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # lnskew0 output (p. 4)
  expect_manual_output_match(res, "Transform\\s+k\\s+\\[95%\\s+conf\\.\\s+interval\\]\\s+Skewness")
  expect_manual_output_match(res, "ln\\(studytim\\w*-k\\)\\s+-11\\.01181\\s+-infinity\\s+-\\.9477328\\s+-\\.0000173")

  # swilk, lnnormal output (p. 4)
  expect_manual_output_match(res, "Shapiro-\\s*Wilk W test for 3-parameter lognormal data")
  expect_manual_output_match(res, "Variable\\s*\\|?\\s*Obs\\s+W\\s+V\\s+z\\s+Prob>z")
  expect_manual_row_approx(
    res, "^\\s*lnstudytimek\\s*\\|?\\s*",
    c(48, 0.97064, 1.337, 1.261, 0.10363),
    tol = c(0, 5e-6, 5e-4, 5e-4, 5e-6),
    label = "swilk lnstudytimek, lnnormal"
  )

  expect_equal(manual_num(res, "R_N"), 48)
  expect_equal(manual_num(res, "R_W"), 0.97064, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_V"), 1.337, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_Z"), 1.261, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P"), 0.10363, tolerance = 5e-6)
})

test_that("swilk options: generate(newvar) creates W coefficient variable (pp. 1-2)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "swilk mpg, generate(wcoef)",
      "describe wcoef"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bwcoef\\b")
})

test_that("sfrancia options: boxcox differs from default log transform (pp. 2-3)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sfrancia mpg",
      'display "DEF_Z=" r(z)',
      'display "DEF_P=" r(p)',
      "sfrancia mpg, boxcox",
      'display "BC_Z=" r(z)',
      'display "BC_P=" r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  def_z <- manual_num(res, "DEF_Z")
  bc_z <- manual_num(res, "BC_Z")
  expect_true(is.finite(def_z) && is.finite(bc_z))
  # Box-Cox (Royston 1983) uses a different normal approximation than log (Royston 1993a)
  expect_false(isTRUE(all.equal(def_z, bc_z, tolerance = 1e-6)),
    info = paste("sfrancia boxcox produced identical z to default:", def_z, "vs", bc_z)
  )
})
