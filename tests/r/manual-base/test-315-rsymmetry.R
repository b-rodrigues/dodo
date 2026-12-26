# Stata 19 Base Reference Manual — symmetry
# https://www.stata.com/manuals/rsymmetry.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (iran.dta, pp. 3-4):
#     use "iran.dta"
#     describe
#     list in 1/5
#     symmetry before after
#     symmetry before after, contrib exact mh notable
#   Example 2 (bd163.dta, pp. 5-7):
#     use "bd163.dta"
#     list, noobs divider
#     symmetry case control [fweight=count]
#     encode case, gen(ca)
#     encode control, gen(co)
#     label values ca
#     label values co
#     list in 1/4
#     symmetry ca co [fw=count], notable trend cc
#   Immediate syntax (p. 2):
#     symmi 47 56 38 \ 28 61 31 \ 26 47 10

test_that("symmetry: example 1 default output and stored results (iran.dta, pp. 3-4)", {
  res <- run_manual_example(
    c(
      'use "iran.dta", clear',
      "describe",
      "list in 1/5",
      "symmetry before after",
      'display "R_NPAIR=" r(N_pair)',
      'display "R_CHI2=" r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" r(p)',
      'display "R_CHI2_SM=" r(chi2_sm)',
      'display "R_DF_SM=" r(df_sm)',
      'display "R_P_SM=" r(p_sm)'
    ),
    data = c("iran")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # describe (p. 3)
  expect_manual_output_match(res, "Observations:\\s*344")
  expect_manual_output_match(res, "Variables:\\s*2")
  expect_manual_output_match(res, "before\\s+byte\\s+%8\\.0g\\s+vlab\\s+Public opinion before IC")
  expect_manual_output_match(res, "after\\s+byte\\s+%8\\.0g\\s+vlab\\s+Public opinion after IC")

  # list in 1/5 (p. 3)
  expect_manual_output_match(res, "1\\.\\s+Agree\\s+Agree")
  expect_manual_output_match(res, "2\\.\\s+Agree\\s+Disagree")
  expect_manual_output_match(res, "3\\.\\s+Agree\\s+Unsure")
  expect_manual_output_match(res, "4\\.\\s+Disagree\\s+Agree")
  expect_manual_output_match(res, "5\\.\\s+Disagree\\s+Disagree")

  # Contingency table (p. 4)
  expect_manual_output_match(res, "Agree\\s+47\\s+56\\s+38\\s+141")
  expect_manual_output_match(res, "Disagree\\s+28\\s+61\\s+31\\s+120")
  expect_manual_output_match(res, "Unsure\\s+26\\s+47\\s+10\\s+83")
  expect_manual_output_match(res, "Total\\s+101\\s+164\\s+79\\s+344")

  # Test rows (p. 4)
  expect_manual_row_approx(
    res, "Symmetry \\(asymptotic\\)\\s+",
    c(14.87, 3, 0.0019),
    tol = c(0.005, 0, 5e-5),
    label = "symmetry asymptotic"
  )
  expect_manual_row_approx(
    res, "Marginal homogeneity \\(Stuart-\\s*Maxwell\\)\\s+",
    c(14.78, 2, 0.0006),
    tol = c(0.005, 0, 5e-5),
    label = "Stuart-Maxwell"
  )

  # Stored results (p. 7) — exact R oracle values
  expect_equal(manual_num(res, "R_NPAIR"), 344)
  expect_equal(manual_num(res, "R_CHI2"), 14.8653846154, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF"), 3)
  expect_equal(manual_num(res, "R_P"), 0.0019353765, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2_SM"), 14.7782505910, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_SM"), 2)
  expect_equal(manual_num(res, "R_P_SM"), 0.0006179362, tolerance = 1e-8)
})

test_that("symmetry: example 1 contrib exact mh notable (iran.dta, p. 4)", {
  res <- run_manual_example(
    c(
      'use "iran.dta", clear',
      "symmetry before after, contrib exact mh notable",
      'display "R_NPAIR=" r(N_pair)',
      'display "R_CHI2=" r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" r(p)',
      'display "R_CHI2_SM=" r(chi2_sm)',
      'display "R_DF_SM=" r(df_sm)',
      'display "R_P_SM=" r(p_sm)',
      'display "R_CHI2_B=" r(chi2_b)',
      'display "R_DF_B=" r(df_b)',
      'display "R_P_B=" r(p_b)',
      'display "R_CHI2_ND=" r(chi2_nd)',
      'display "R_DF_ND=" r(df_nd)',
      'display "R_P_ND=" r(p_nd)',
      'display "R_P_EXACT=" r(p_exact)'
    ),
    data = c("iran")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # notable suppresses contingency table
  expect_false(any(grepl("Agree\\s+47\\s+56\\s+38\\s+141", res$lines, perl = TRUE)))

  # Contributions (p. 4)
  expect_manual_row_approx(res, "n1_2 & n2_1\\s+", c(9.3333), tol = 5e-5, label = "n1_2 & n2_1")
  expect_manual_row_approx(res, "n1_3 & n3_1\\s+", c(2.2500), tol = 5e-5, label = "n1_3 & n3_1")
  expect_manual_row_approx(res, "n2_3 & n3_2\\s+", c(3.2821), tol = 5e-5, label = "n2_3 & n3_2")

  # Test table (p. 4)
  expect_manual_row_approx(res, "Symmetry \\(asymptotic\\)\\s+", c(14.87, 3, 0.0019), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Marginal homogeneity \\(Stuart-\\s*Maxwell\\)\\s+", c(14.78, 2, 0.0006), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Marginal homogeneity \\(Bickenboller\\)\\s+", c(13.53, 2, 0.0012), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Marginal homogeneity \\(no diagonals\\)\\s+", c(15.25, 2, 0.0005), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Symmetry \\(exact significance probability\\)\\s+", c(0.0018), tol = 5e-5)

  # Stored results (p. 7) — exact R oracle values
  expect_equal(manual_num(res, "R_NPAIR"), 344)
  expect_equal(manual_num(res, "R_CHI2"), 14.8653846154, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF"), 3)
  expect_equal(manual_num(res, "R_P"), 0.0019353765, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2_SM"), 14.7782505910, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_SM"), 2)
  expect_equal(manual_num(res, "R_P_SM"), 0.0006179362, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2_B"), 13.5272370885, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_B"), 2)
  expect_equal(manual_num(res, "R_P_B"), 0.0011550420, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2_ND"), 15.2494027674, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_ND"), 2)
  expect_equal(manual_num(res, "R_P_ND"), 0.0004882410, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_P_EXACT"), 0.0018332574, tolerance = 1e-8)
})

test_that("symmetry: example 2 fweight and linear trend cc (bd163.dta, pp. 5-7)", {
  res <- run_manual_example(
    c(
      'use "bd163.dta", clear',
      "list, noobs divider",
      "symmetry case control [fweight=count]",
      'display "EX2A_NPAIR=" r(N_pair)',
      'display "EX2A_CHI2=" r(chi2)',
      'display "EX2A_DF=" r(df)',
      'display "EX2A_P=" r(p)',
      'display "EX2A_CHI2_SM=" r(chi2_sm)',
      'display "EX2A_DF_SM=" r(df_sm)',
      'display "EX2A_P_SM=" r(p_sm)',
      "encode case, gen(ca)",
      "encode control, gen(co)",
      "label values ca",
      "label values co",
      "list in 1/4",
      "symmetry ca co [fw=count], notable trend cc",
      'display "EX2B_CHI2_T=" r(chi2_t)',
      'display "EX2B_P_TREND=" r(p_trend)'
    ),
    data = c("bd163")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list, noobs divider (p. 5)
  expect_manual_output_match(res, "0\\s+0\\s+6")
  expect_manual_output_match(res, "0\\.626\\+\\s+0\\s+12")
  expect_manual_output_match(res, "0\\.626\\+\\s+0\\.626\\+\\s+1")

  # Contingency table (p. 6)
  expect_manual_output_match(res, "^\\s*0\\s+6\\s+2\\s+3\\s+1\\s+12")
  expect_manual_output_match(res, "0\\.1-0\\.299\\s+9\\s+4\\s+2\\s+1\\s+16")
  expect_manual_output_match(res, "0\\.3-0\\.625\\s+9\\s+2\\s+3\\s+1\\s+15")
  expect_manual_output_match(res, "0\\.626\\+\\s+12\\s+1\\s+2\\s+1\\s+16")
  expect_manual_output_match(res, "Total\\s+36\\s+9\\s+10\\s+4\\s+59")

  # Test rows (p. 6)
  expect_manual_row_approx(res, "Symmetry \\(asymptotic\\)\\s+", c(17.10, 6, 0.0089), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Marginal homogeneity \\(Stuart-\\s*Maxwell\\)\\s+", c(16.96, 3, 0.0007), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Linear trend in the \\(log\\) RR\\s+", c(14.43, 1, 0.0001), tol = c(0.005, 0, 5e-5))

  # Stored results (p. 7) — exact R oracle values
  expect_equal(manual_num(res, "EX2A_NPAIR"), 59)
  expect_equal(manual_num(res, "EX2A_CHI2"), 17.0955710956, tolerance = 1e-8)
  expect_equal(manual_num(res, "EX2A_DF"), 6)
  expect_equal(manual_num(res, "EX2A_P"), 0.0089383500, tolerance = 1e-8)
  expect_equal(manual_num(res, "EX2A_CHI2_SM"), 16.9584682797, tolerance = 1e-8)
  expect_equal(manual_num(res, "EX2A_DF_SM"), 3)
  expect_equal(manual_num(res, "EX2A_P_SM"), 0.0007207790, tolerance = 1e-8)
  expect_equal(manual_num(res, "EX2B_CHI2_T"), 14.4306282723, tolerance = 1e-6)
  expect_equal(manual_num(res, "EX2B_P_TREND"), 0.0001454179, tolerance = 1e-7)
})

test_that("symmi: immediate form matches example 1 table (p. 2)", {
  res <- run_manual_example(
    c(
      "symmi 47 56 38 \\ 28 61 31 \\ 26 47 10",
      'display "R_NPAIR=" r(N_pair)',
      'display "R_CHI2=" r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" r(p)',
      'display "R_CHI2_SM=" r(chi2_sm)',
      'display "R_DF_SM=" r(df_sm)',
      'display "R_P_SM=" r(p_sm)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Symmetry \\(asymptotic\\)\\s+", c(14.87, 3, 0.0019), tol = c(0.005, 0, 5e-5))
  expect_manual_row_approx(res, "Marginal homogeneity \\(Stuart-\\s*Maxwell\\)\\s+", c(14.78, 2, 0.0006), tol = c(0.005, 0, 5e-5))
  expect_equal(manual_num(res, "R_NPAIR"), 344)
  expect_equal(manual_num(res, "R_CHI2"), 14.8653846154, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF"), 3)
  expect_equal(manual_num(res, "R_P"), 0.0019353765, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_CHI2_SM"), 14.7782505910, tolerance = 1e-8)
  expect_equal(manual_num(res, "R_DF_SM"), 2)
  expect_equal(manual_num(res, "R_P_SM"), 0.0006179362, tolerance = 1e-8)
})
