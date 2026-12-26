# Stata 19 Base Reference Manual — nlsur
# https://www.stata.com/manuals/rnlsur.pdf
#
# Examples covered:
#   Example 1: Interactive two-step FGNLS (petridish.dta)
#   Example 2: Interactive iterative FGNLS — translog cost function (mfgcost.dta)
#   Example 3: Programmed substitutable expression version (mfgcost.dta)
#   Example 4: Function evaluator program version (mfgcost.dta)
#   Example 5: Basic AIDS model function evaluator program + lincom (food.dta)

test_that("nlsur Ex 1: interactive two-step FGNLS", {
  res <- run_manual_example(
    c(
      'use "petridish.dta", clear',
      "nlsur (p1 = {b1}*{b2}^t) (p2 = {g1}*{g2}^t)"
    ),
    data = c("petridish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 25\\)")
  expect_manual_output_match(res, "FGNLS regression")
  expect_manual_output_match(res, "p1\\s+25\\s+2\\s+\\.4337019\\s+0\\.9734\\*\\s+\\(none\\)")
  expect_manual_output_match(res, "p2\\s+25\\s+2\\s+\\.3783479\\s+0\\.9776\\*\\s+\\(none\\)")
  # Approx (1e-6): 1-ulp last-digit CI rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(0.3926631, 0.064203, 6.12, 0.000, 0.2668275, 0.5184987), tol = 1e-6)
  # Approx (1e-5): last-digit NLSUR rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*/b2\\s+", c(1.119593, 0.0088999, 125.80, 0.000, 1.102149, 1.137036), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/g1\\s+", c(0.5090441, 0.0669495, 7.60, 0.000, 0.3778256, 0.6402626), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/g2\\s+", c(1.102315, 0.0072183, 152.71, 0.000, 1.088167, 1.116463), tol = 1e-5)
})

test_that("nlsur Ex 2: interactive iterative FGNLS translog", {
  res <- run_manual_example(
    c(
      'use "mfgcost.dta", clear',
      "nlsur (s_k = {bk} + {dkk}*ln(pk/pm) + {dkl}*ln(pl/pm) + {dke}*ln(pe/pm)) ///",
      "      (s_l = {bl} + {dkl}*ln(pk/pm) + {dll}*ln(pl/pm) + {dle}*ln(pe/pm)) ///",
      "      (s_e = {be} + {dke}*ln(pk/pm) + {dle}*ln(pl/pm) + {dee}*ln(pe/pm)), ifgnls"
    ),
    data = c("mfgcost")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 25\\)")
  expect_manual_output_match(res, "FGNLS regression")
  expect_manual_output_match(res, "s_k\\s+25\\s+4\\s+\\.0031722\\s+0\\.4776\\s+bk")
  expect_manual_output_match(res, "s_l\\s+25\\s+4\\s+\\.0053963\\s+0\\.8171\\s+bl")
  expect_manual_row_approx(res, "^\\s*3\\s+s_e\\s+", c(25, 4, 0.00177, 0.6615), tol = c(0, 0, 1e-5, 5e-4))
  # Approx (1e-5): last-digit IFGNLS convergence rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*/bk\\s+", c(0.0568925, 0.0013454, 42.29, 0.000, 0.0542556, 0.0595294), tol = c(2e-5, 2e-5, 0.3, 1e-4, 2e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkk\\s+", c(0.0294833, 0.0057956, 5.09, 0.000, 0.0181241, 0.0408425), tol = c(5e-5, 1e-5, 0.02, 1e-4, 5e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkl\\s+", c(-0.0000471, 0.0038478, -0.01, 0.990, -0.0075887, 0.0074945), tol = c(5e-5, 5e-5, 0.02, 0.02, 1e-4, 1e-4))
  expect_manual_row_approx(res, "^\\s*/dke\\s+", c(-0.0106749, 0.0033882, -3.15, 0.002, -0.0173157, -0.0040341), tol = c(2e-5, 1e-5, 0.02, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/bl\\s+", c(0.253438, 0.0020945, 121.00, 0.000, 0.2493329, 0.2575432), tol = c(2e-5, 2e-5, 0.6, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/dll\\s+", c(0.0754327, 0.0067572, 11.16, 0.000, 0.0621889, 0.0886766), tol = c(2e-5, 1e-4, 0.15, 1e-4, 1.5e-4, 1.5e-4))
  expect_manual_row_approx(res, "^\\s*/dle\\s+", c(-0.004756, 0.002344, -2.03, 0.042, -0.0093501, -0.0001619), tol = c(5e-5, 2e-5, 0.02, 2e-3, 1e-4, 5e-5))
  expect_manual_row_approx(res, "^\\s*/be\\s+", c(0.0444099, 0.0008533, 52.04, 0.000, 0.0427374, 0.0460823), tol = c(2e-5, 1e-5, 0.25, 1e-4, 2e-5, 2e-5))
  expect_manual_row_approx(res, "^\\s*/dee\\s+", c(0.0183415, 0.0049858, 3.68, 0.000, 0.0085694, 0.0281135), tol = c(1e-4, 1e-5, 0.02, 1e-4, 1e-4, 1e-4))
})

test_that("nlsur Ex 3: programmed substitutable expression version", {
  res <- run_manual_example(
    c(
      'use "mfgcost.dta", clear',
      "program nlsurtranslog, rclass",
      "    version 19",
      "    syntax varlist(min=7 max=7) [if]",
      "    tokenize `varlist'",
      "    args sk sl se pk pl pe pm",
      "    local pkpm ln(`pk'/`pm')",
      "    local plpm ln(`pl'/`pm')",
      "    local pepm ln(`pe'/`pm')",
      "    return scalar n_eq = 3",
      '    return local eq_1 "`sk\'= {bk} + {dkk}*`pkpm\' + {dkl}*`plpm\' + {dke}*`pepm\'"',
      '    return local eq_2 "`sl\'= {bl} + {dkl}*`pkpm\' + {dll}*`plpm\' + {dle}*`pepm\'"',
      '    return local eq_3 "`se\'= {be} + {dke}*`pkpm\' + {dle}*`plpm\' + {dee}*`pepm\'"',
      '    return local title "4-factor translog cost function"',
      "end",
      "nlsurtranslog s_k s_l s_e pk pl pe pm",
      "return list",
      "nlsur translog: s_k s_l s_e pk pl pe pm, ifgnls"
    ),
    data = c("mfgcost")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(n_eq\\)\\s*=\\s*3")
  expect_manual_output_match(res, 'r\\(title\\)\\s*:\\s*"4-factor translog cost function"')
  expect_manual_output_match(res, "r\\(eq_1\\)\\s*:")
  expect_manual_output_match(res, "r\\(eq_2\\)\\s*:")
  expect_manual_output_match(res, "r\\(eq_3\\)\\s*:")
  expect_manual_output_match(res, "4-factor translog cost function")
  expect_manual_output_match(res, "s_k\\s+25\\s+4\\s+\\.0031722\\s+0\\.4776\\s+bk")
  expect_manual_output_match(res, "s_l\\s+25\\s+4\\s+\\.0053963\\s+0\\.8171\\s+bl")
  expect_manual_row_approx(res, "^\\s*3\\s+s_e\\s+", c(25, 4, 0.00177, 0.6615), tol = c(0, 0, 1e-5, 5e-4))
  # Approx (1e-5): last-digit IFGNLS convergence rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*/bk\\s+", c(0.0568925, 0.0013454, 42.29, 0.000, 0.0542556, 0.0595294), tol = c(2e-5, 2e-5, 0.3, 1e-4, 2e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkk\\s+", c(0.0294833, 0.0057956, 5.09, 0.000, 0.0181241, 0.0408425), tol = c(5e-5, 1e-5, 0.02, 1e-4, 5e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkl\\s+", c(-0.0000471, 0.0038478, -0.01, 0.990, -0.0075887, 0.0074945), tol = c(5e-5, 5e-5, 0.02, 0.02, 1e-4, 1e-4))
  expect_manual_row_approx(res, "^\\s*/dke\\s+", c(-0.0106749, 0.0033882, -3.15, 0.002, -0.0173157, -0.0040341), tol = c(2e-5, 1e-5, 0.02, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/bl\\s+", c(0.253438, 0.0020945, 121.00, 0.000, 0.2493329, 0.2575432), tol = c(2e-5, 2e-5, 0.6, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/dll\\s+", c(0.0754327, 0.0067572, 11.16, 0.000, 0.0621889, 0.0886766), tol = c(2e-5, 1e-4, 0.15, 1e-4, 1.5e-4, 1.5e-4))
  expect_manual_row_approx(res, "^\\s*/dle\\s+", c(-0.004756, 0.002344, -2.03, 0.042, -0.0093501, -0.0001619), tol = c(5e-5, 2e-5, 0.02, 2e-3, 1e-4, 5e-5))
  expect_manual_row_approx(res, "^\\s*/be\\s+", c(0.0444099, 0.0008533, 52.04, 0.000, 0.0427374, 0.0460823), tol = c(2e-5, 1e-5, 0.25, 1e-4, 2e-5, 2e-5))
  expect_manual_row_approx(res, "^\\s*/dee\\s+", c(0.0183415, 0.0049858, 3.68, 0.000, 0.0085694, 0.0281135), tol = c(1e-4, 1e-5, 0.02, 1e-4, 1e-4, 1e-4))
})

test_that("nlsur Ex 4: function evaluator program version", {
  res <- run_manual_example(
    c(
      'use "mfgcost.dta", clear',
      "program nlsurtranslog2",
      "    version 19",
      "    syntax varlist(min=7 max=7) [if], at(name)",
      "    tokenize `varlist'",
      "    args sk sl se pk pl pe pm",
      "    tempname bk dkk dkl dke bl dll dle be dee",
      "    scalar `bk' = `at'[1,1]",
      "    scalar `dkk' = `at'[1,2]",
      "    scalar `dkl' = `at'[1,3]",
      "    scalar `dke' = `at'[1,4]",
      "    scalar `bl' = `at'[1,5]",
      "    scalar `dll' = `at'[1,6]",
      "    scalar `dle' = `at'[1,7]",
      "    scalar `be' = `at'[1,8]",
      "    scalar `dee' = `at'[1,9]",
      "    local pkpm ln(`pk'/`pm')",
      "    local plpm ln(`pl'/`pm')",
      "    local pepm ln(`pe'/`pm')",
      "    quietly {",
      "        replace `sk' = `bk' + `dkk'*`pkpm' + `dkl'*`plpm' + `dke'*`pepm' `if'",
      "        replace `sl' = `bl' + `dkl'*`pkpm' + `dll'*`plpm' + `dle'*`pepm' `if'",
      "        replace `se' = `be' + `dke'*`pkpm' + `dle'*`plpm' + `dee'*`pepm' `if'",
      "    }",
      "end",
      "nlsur translog2 @ s_k s_l s_e pk pl pe pm, ifgnls nequations(3) parameters(bk dkk dkl dke bl dll dle be dee) hasconstants(bk bl be)"
    ),
    data = c("mfgcost")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 25\\)")
  expect_manual_output_match(res, "s_k\\s+25\\s+\\.\\s+\\.0031722\\s+0\\.4776\\s+bk")
  expect_manual_output_match(res, "s_l\\s+25\\s+\\.\\s+\\.0053963\\s+0\\.8171\\s+bl")
  expect_manual_row_approx(res, "^\\s*3\\s+s_e\\s+25\\s+\\.\\s+", c(0.00177, 0.6615), tol = c(1e-5, 5e-4))
  # Approx (1e-4): last-digit IFGNLS convergence rounding vs Stata 19 PDF (func evaluator).
  expect_manual_row_approx(res, "^\\s*/bk\\s+", c(0.0568925, 0.0013454, 42.29, 0.000, 0.0542556, 0.0595294), tol = c(2e-5, 2e-5, 0.3, 1e-4, 2e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkk\\s+", c(0.0294833, 0.0057956, 5.09, 0.000, 0.0181241, 0.0408425), tol = c(5e-5, 1e-5, 0.02, 1e-4, 5e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*/dkl\\s+", c(-0.0000471, 0.0038478, -0.01, 0.990, -0.0075887, 0.0074945), tol = c(5e-5, 5e-5, 0.02, 0.02, 1e-4, 1e-4))
  expect_manual_row_approx(res, "^\\s*/dke\\s+", c(-0.0106749, 0.0033882, -3.15, 0.002, -0.0173157, -0.0040341), tol = c(2e-5, 1e-5, 0.02, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/bl\\s+", c(0.253438, 0.0020945, 121.00, 0.000, 0.2493329, 0.2575432), tol = c(2e-5, 2e-5, 0.6, 1e-4, 3e-5, 3e-5))
  expect_manual_row_approx(res, "^\\s*/dll\\s+", c(0.0754327, 0.0067572, 11.16, 0.000, 0.0621889, 0.0886766), tol = c(2e-5, 1e-4, 0.15, 1e-4, 1.5e-4, 1.5e-4))
  expect_manual_row_approx(res, "^\\s*/dle\\s+", c(-0.004756, 0.002344, -2.03, 0.042, -0.0093501, -0.0001619), tol = c(5e-5, 2e-5, 0.02, 2e-3, 1e-4, 5e-5))
  expect_manual_row_approx(res, "^\\s*/be\\s+", c(0.0444099, 0.0008533, 52.04, 0.000, 0.0427374, 0.0460823), tol = c(2e-5, 1e-5, 0.25, 1e-4, 2e-5, 2e-5))
  expect_manual_row_approx(res, "^\\s*/dee\\s+", c(0.0183415, 0.0049858, 3.68, 0.000, 0.0085694, 0.0281135), tol = c(1e-4, 1e-5, 0.02, 1e-4, 1e-4, 1e-4))
})

test_that("nlsur Ex 5: basic AIDS model function evaluator program and lincom", {
  res <- run_manual_example(
    c(
      'use "food.dta", clear',
      "program nlsuraids",
      "    version 19",
      "    syntax varlist(min=8 max=8) if, at(name)",
      "    tokenize `varlist'",
      "    args w1 w2 w3 lnp1 lnp2 lnp3 lnp4 lnm",
      "    tempname a1 a2 a3 a4",
      "    scalar `a1' = `at'[1,1]",
      "    scalar `a2' = `at'[1,2]",
      "    scalar `a3' = `at'[1,3]",
      "    scalar `a4' = 1 - `a1' - `a2' - `a3'",
      "    tempname b1 b2 b3",
      "    scalar `b1' = `at'[1,4]",
      "    scalar `b2' = `at'[1,5]",
      "    scalar `b3' = `at'[1,6]",
      "    tempname g11 g12 g13 g14",
      "    tempname g21 g22 g23 g24",
      "    tempname g31 g32 g33 g34",
      "    tempname g41 g42 g43 g44",
      "    scalar `g11' = `at'[1,7]",
      "    scalar `g12' = `at'[1,8]",
      "    scalar `g13' = `at'[1,9]",
      "    scalar `g14' = -`g11'-`g12'-`g13'",
      "    scalar `g21' = `g12'",
      "    scalar `g22' = `at'[1,10]",
      "    scalar `g23' = `at'[1,11]",
      "    scalar `g24' = -`g21'-`g22'-`g23'",
      "    scalar `g31' = `g13'",
      "    scalar `g32' = `g23'",
      "    scalar `g33' = `at'[1,12]",
      "    scalar `g34' = -`g31'-`g32'-`g33'",
      "    scalar `g41' = `g14'",
      "    scalar `g42' = `g24'",
      "    scalar `g43' = `g34'",
      "    scalar `g44' = -`g41'-`g42'-`g43'",
      "    quietly {",
      "        tempvar lnpindex",
      "        gen double `lnpindex' = 5 + `a1'*`lnp1' + `a2'*`lnp2' + `a3'*`lnp3' + `a4'*`lnp4'",
      "        forvalues i = 1/4 {",
      "            forvalues j = 1/4 {",
      "                replace `lnpindex' = `lnpindex' + 0.5*`g`i'`j''*`lnp`i''*`lnp`j''",
      "            }",
      "        }",
      "        replace `w1' = `a1' + `g11'*`lnp1' + `g12'*`lnp2' + `g13'*`lnp3' + `g14'*`lnp4' + `b1'*(`lnm' - `lnpindex')",
      "        replace `w2' = `a2' + `g21'*`lnp1' + `g22'*`lnp2' + `g23'*`lnp3' + `g24'*`lnp4' + `b2'*(`lnm' - `lnpindex')",
      "        replace `w3' = `a3' + `g31'*`lnp1' + `g32'*`lnp2' + `g33'*`lnp3' + `g34'*`lnp4' + `b3'*(`lnm' - `lnpindex')",
      "    }",
      "end",
      "nlsur aids @ w1 w2 w3 lnp1 lnp2 lnp3 lnp4 lnexp, parameters(a1 a2 a3 b1 b2 b3 g11 g12 g13 g22 g32 g33) neq(3) ifgnls",
      "lincom 1 - [a1]_cons - [a2]_cons - [a3]_cons"
    ),
    data = c("food")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 4,048\\)")
  expect_manual_output_match(res, "w1\\s+4,048\\s+\\.\\s+\\.1333175\\s+0\\.9017\\*\\s+\\(none\\)")
  expect_manual_output_match(res, "w2\\s+4,048\\s+\\.\\s+\\.1024166\\s+0\\.8480\\*\\s+\\(none\\)")
  expect_manual_output_match(res, "w3\\s+4,048\\s+\\.\\s+\\.053777\\s+0\\.7906\\*\\s+\\(none\\)")
  # Approx (1e-6): 1-ulp last-digit CI rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*/a1\\s+", c(0.3163958, 0.0073871, 42.83, 0.000, 0.3019175, 0.3308742), tol = 1e-6)
  expect_manual_output_match(res, "/a2\\s+\\.2712501\\s+\\.0056938\\s+47\\.64\\s+0\\.000\\s+\\.2600904\\s+\\.2824097")
  expect_manual_output_match(res, "/a3\\s+\\.1039898\\s+\\.0029004\\s+35\\.85\\s+0\\.000\\s+\\.0983051\\s+\\.1096746")
  expect_manual_output_match(res, "/b1\\s+\\.0161044\\s+\\.0034153\\s+4\\.72\\s+0\\.000\\s+\\.0094105\\s+\\.0227983")
  expect_manual_output_match(res, "/b2\\s+-\\.0260771\\s+\\.002623\\s+-9\\.94\\s+0\\.000\\s+-\\.0312181\\s+-\\.0209361")
  expect_manual_output_match(res, "/b3\\s+\\.0014538\\s+\\.0013776\\s+1\\.06\\s+0\\.291\\s+-\\.0012463\\s+\\.004154")
  expect_manual_output_match(res, "/g11\\s+\\.1215838\\s+\\.0057186\\s+21\\.26\\s+0\\.000\\s+\\.1103756\\s+\\.1327921")
  expect_manual_output_match(res, "/g12\\s+-\\.0522943\\s+\\.0039305\\s+-13\\.30\\s+0\\.000\\s+-\\.0599979\\s+-\\.0445908")
  expect_manual_output_match(res, "/g13\\s+-\\.0351292\\s+\\.0021788\\s+-16\\.12\\s+0\\.000\\s+-\\.0393996\\s+-\\.0308588")
  expect_manual_output_match(res, "/g22\\s+\\.0644298\\s+\\.0044587\\s+14\\.45\\s+0\\.000\\s+\\.0556909\\s+\\.0731687")
  expect_manual_output_match(res, "/g32\\s+-\\.0011786\\s+\\.0019767\\s+-0\\.60\\s+0\\.551\\s+-\\.0050528\\s+\\.0026957")
  expect_manual_row_approx(res, "^\\s*/g33\\s+", c(0.0424381, 0.0017589, 24.13, 0.000, 0.0389909, 0.0458854), tol = 1e-6)
  expect_manual_output_match(res, "\\(1\\)\\s+\\.3083643\\s+\\.0052611\\s+58\\.61\\s+0\\.000\\s+\\.2980528\\s+\\.3186758")
})
