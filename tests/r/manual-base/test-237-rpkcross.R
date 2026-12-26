# Stata 19 Base Reference Manual — pkcross
# https://www.stata.com/manuals/rpkcross.pdf
#
# All offline examples from the manual (Examples 1-4):
#   Example 1 (chowliu.dta):
#     use "chowliu.dta"
#     pkshape id seq period1 period2, order(RT TR)
#     pkcross outcome
#     pkcross outcome, param(1)
#   Example 2 (balaam.dta):
#     use "balaam.dta", clear
#     list, sep(0)
#     replace seq = subinstr(seq, "-", "0", .)
#     pkshape id seq period1 period2 period3
#     pkcross outcome, sequential
#   Example 3 (pkdata.dta):
#     use "pkdata.dta", clear
#     pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)
#     pkshape id seq auc*, order(RT TR)
#     sort period id
#     list, sep(8)
#     pkcross outcome
#   Example 4 (nobalance.dta):
#     use "nobalance.dta", clear
#     list, sep(4)
#     pkshape cow seq period1 period2 period3 period4
#     pkcross outcome, model(block cow|block period|block treat carry) sequential

test_that("pkcross: Example 1 (chowliu 2x2 default param(3) and param(1))", {
  res <- run_manual_example(
    c(
      'use "chowliu.dta", clear',
      "pkshape id seq period1 period2, order(RT TR)",
      "pkcross outcome",
      'display "=== PARAM1 ==="',
      "pkcross outcome, param(1)"
    ),
    data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Split output so param(3) and param(1) rows cannot cross-match.
  split_idx <- grep("^=== PARAM1 ===$", res$lines)
  expect_length(split_idx, 1L)
  p3 <- list(lines = res$lines[seq_len(split_idx - 1L)], output = res$output)
  p1 <- list(lines = res$lines[seq.int(split_idx + 1L, length(res$lines))], output = res$output)

  # Default param(3) headers and ANOVA table (manual p. 4).
  expect_manual_output_match(p3, "Sequence\\s+variable\\s*=\\s*sequence")
  expect_manual_output_match(p3, "Period\\s+variable\\s*=\\s*period")
  expect_manual_output_match(p3, "Treatment\\s+variable\\s*=\\s*treat")
  expect_manual_output_match(p3, "Carryover\\s+variable\\s*=\\s*carry")
  expect_manual_output_match(p3, "ID\\s+variable\\s*=\\s*id")
  expect_manual_output_match(p3, "Analysis of variance \\(ANOVA\\) for a 2x2 crossover study")
  expect_manual_output_match(p3, "Source of variation\\s+Partial SS\\s+df\\s+MS\\s+F\\s+Prob > F")
  expect_manual_output_match(p3, "^\\s*Intersubjects\\s*$")
  expect_manual_output_match(p3, "^\\s*Intrasubjects\\s*$")
  expect_manual_row_approx(p3, "^\\s*Sequence effect\\s+", c(276.00, 1, 276.00, 0.37, 0.5468), tol = 5e-3, label = "p3 Sequence")
  expect_manual_row_approx(p3, "^\\s*Residuals\\s+", c(16211.49, 22, 736.89, 4.41, 0.0005), tol = 5e-3, label = "p3 Inter Residuals")
  expect_manual_row_approx(p3, "^\\s*Treatment effect\\s+", c(62.79, 1, 62.79, 0.38, 0.5463), tol = 5e-3, label = "p3 Treatment")
  expect_manual_row_approx(p3, "^\\s*Period effect\\s+", c(35.97, 1, 35.97, 0.22, 0.6474), tol = 5e-3, label = "p3 Period")
  expect_manual_row_approx(p3, "^\\s*Residuals\\s+", c(3679.43, 22, 167.25), tol = 5e-3, label = "p3 Intra Residuals")
  expect_manual_row_approx(p3, "^\\s*Total\\s+", c(20265.68, 47), tol = 5e-3, label = "p3 Total")
  expect_manual_row_approx(p3, "Omnibus measure of separability of treatment and carryover\\s*=\\s*", c(29.2893), tol = 5e-5, label = "p3 Separability")

  # param(1) headers and ANOVA table (manual p. 4).
  expect_manual_output_match(p1, "Sequence\\s+variable\\s*=\\s*sequence")
  expect_manual_output_match(p1, "Period\\s+variable\\s*=\\s*period")
  expect_manual_output_match(p1, "Treatment\\s+variable\\s*=\\s*treat")
  expect_manual_output_match(p1, "Carryover\\s+variable\\s*=\\s*carry")
  expect_manual_output_match(p1, "ID\\s+variable\\s*=\\s*id")
  expect_manual_output_match(p1, "Analysis of variance \\(ANOVA\\) for a 2x2 crossover study")
  expect_manual_output_match(p1, "Source of variation\\s+Partial SS\\s+df\\s+MS\\s+F\\s+Prob > F")
  expect_manual_row_approx(p1, "^\\s*Treatment effect\\s+", c(301.04, 1, 301.04, 0.67, 0.4189), tol = 5e-3, label = "p1 Treatment")
  expect_manual_row_approx(p1, "^\\s*Period effect\\s+", c(255.62, 1, 255.62, 0.57, 0.4561), tol = 5e-3, label = "p1 Period")
  expect_manual_row_approx(p1, "^\\s*Carryover effect\\s+", c(276.00, 1, 276.00, 0.61, 0.4388), tol = 5e-3, label = "p1 Carryover")
  expect_manual_row_approx(p1, "^\\s*Residuals\\s+", c(19890.92, 44, 452.07), tol = 5e-3, label = "p1 Residuals")
  expect_manual_row_approx(p1, "^\\s*Total\\s+", c(20265.68, 47), tol = 5e-3, label = "p1 Total")
  expect_manual_row_approx(p1, "Omnibus measure of separability of treatment and carryover\\s*=\\s*", c(29.2893), tol = 5e-5, label = "p1 Separability")
})

test_that("pkcross: Example 2 (balaam sequential crossover)", {
  res <- run_manual_example(
    c(
      'use "balaam.dta", clear',
      "list, sep(0)",
      'replace seq = subinstr(seq, "-", "0", .)',
      "pkshape id seq period1 period2 period3",
      "pkcross outcome, sequential"
    ),
    data = c("balaam")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Spot-check listed data rows (manual p. 5) and replace count (p. 6).
  expect_manual_row_approx(res, "^\\s*1\\.\\s+1\\s+-ab\\s+", c(9, 8.75, 8.75), tol = 5e-3, label = "balaam row 1")
  expect_manual_row_approx(res, "^\\s*9\\.\\s+5\\s+-ba\\s+", c(18, 17.75, 16.75), tol = 5e-3, label = "balaam row 9")
  expect_manual_row_approx(res, "^\\s*14\\.\\s+1\\s+-bb\\s+", c(21, 20, 19.51), tol = 5e-3, label = "balaam row 14")
  expect_manual_row_approx(res, "^\\s*17\\.\\s+4\\s+-bb\\s+", c(25, 22.5, 23.5), tol = 5e-3, label = "balaam row 17")
  expect_manual_output_match(res, "\\(17 real changes made\\)")

  # Header lines and sequential ANOVA table (manual p. 6).
  expect_manual_output_match(res, "Sequence\\s+variable\\s*=\\s*sequence")
  expect_manual_output_match(res, "Period\\s+variable\\s*=\\s*period")
  expect_manual_output_match(res, "Treatment\\s+variable\\s*=\\s*treat")
  expect_manual_output_match(res, "Carryover\\s+variable\\s*=\\s*carry")
  expect_manual_output_match(res, "ID\\s+variable\\s*=\\s*id")
  expect_manual_output_match(res, "Analysis of variance \\(ANOVA\\) for a crossover study")
  expect_manual_output_match(res, "Source of variation\\s+SS\\s+df\\s+MS\\s+F\\s+Prob > F")
  expect_manual_row_approx(res, "^\\s*Sequence effect\\s+", c(285.82, 3, 95.27, 1.01, 0.4180), tol = 5e-3, label = "balaam Sequence")
  expect_manual_row_approx(res, "^\\s*Residuals\\s+", c(1221.49, 13, 93.96, 59.96, 0.0000), tol = 5e-3, label = "balaam Inter Residuals")
  expect_manual_row_approx(res, "^\\s*Period effect\\s+", c(15.13, 2, 7.56, 6.34, 0.0048), tol = 5e-3, label = "balaam Period")
  expect_manual_row_approx(res, "^\\s*Treatment effect\\s+", c(8.48, 1, 8.48, 8.86, 0.0056), tol = 5e-3, label = "balaam Treatment")
  expect_manual_row_approx(res, "^\\s*Carryover effect\\s+", c(0.11, 1, 0.11, 0.12, 0.7366), tol = 5e-3, label = "balaam Carryover")
  expect_manual_row_approx(res, "^\\s*Residuals\\s+", c(29.56, 30, 0.99), tol = 5e-3, label = "balaam Intra Residuals")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(1560.59, 50), tol = 5e-3, label = "balaam Total")
  expect_manual_row_approx(res, "Omnibus measure of separability of treatment and carryover\\s*=\\s*", c(64.6447), tol = 5e-5, label = "balaam Separability")
})

test_that("pkcross: Example 3 (pkdata pkcollapse + pkshape + sort + list + pkcross)", {
  res <- run_manual_example(
    c(
      'use "pkdata.dta", clear',
      "pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)",
      "pkshape id seq auc*, order(RT TR)",
      "sort period id",
      "list, sep(8)",
      "pkcross outcome"
    ),
    data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Reshaped dataset sample rows across all 4 blocks (manual p. 7).
  expect_manual_row_approx(res, "^\\s*1\\.\\s+1\\s+RT\\s+", c(150.9643), tol = 1e-4, label = "pkdata row 1")
  expect_manual_row_approx(res, "^\\s*3\\.\\s+3\\s+RT\\s+", c(160.6548), tol = 1e-4, label = "pkdata row 3")
  expect_manual_row_approx(res, "^\\s*8\\.\\s+8\\s+RT\\s+", c(168.5186), tol = 1e-4, label = "pkdata row 8")
  expect_manual_row_approx(res, "^\\s*9\\.\\s+9\\s+TR\\s+", c(137.0627), tol = 1e-4, label = "pkdata row 9")
  expect_manual_row_approx(res, "^\\s*16\\.\\s+16\\s+TR\\s+", c(145.3823), tol = 1e-4, label = "pkdata row 16")
  expect_manual_row_approx(res, "^\\s*17\\.\\s+1\\s+RT\\s+", c(218.5551), tol = 1e-4, label = "pkdata row 17")
  expect_manual_row_approx(res, "^\\s*24\\.\\s+8\\s+RT\\s+", c(237.8962), tol = 1e-4, label = "pkdata row 24")
  expect_manual_row_approx(res, "^\\s*25\\.\\s+9\\s+TR\\s+", c(139.7382), tol = 1e-4, label = "pkdata row 25")
  expect_manual_row_approx(res, "^\\s*32\\.\\s+16\\s+TR\\s+", c(158.5146), tol = 1e-4, label = "pkdata row 32")

  # Header lines and ANOVA table (manual p. 8).
  expect_manual_output_match(res, "Sequence\\s+variable\\s*=\\s*sequence")
  expect_manual_output_match(res, "Period\\s+variable\\s*=\\s*period")
  expect_manual_output_match(res, "Treatment\\s+variable\\s*=\\s*treat")
  expect_manual_output_match(res, "Carryover\\s+variable\\s*=\\s*carry")
  expect_manual_output_match(res, "ID\\s+variable\\s*=\\s*id")
  expect_manual_output_match(res, "Analysis of variance \\(ANOVA\\) for a 2x2 crossover study")
  expect_manual_output_match(res, "Source of variation\\s+Partial SS\\s+df\\s+MS\\s+F\\s+Prob > F")
  expect_manual_row_approx(res, "^\\s*Sequence effect\\s+", c(378.04, 1, 378.04, 0.29, 0.5961), tol = 5e-3, label = "pkdata Sequence")
  expect_manual_row_approx(res, "^\\s*Residuals\\s+", c(17991.26, 14, 1285.09, 1.40, 0.2691), tol = 5e-3, label = "pkdata Inter Residuals")
  expect_manual_row_approx(res, "^\\s*Treatment effect\\s+", c(455.04, 1, 455.04, 0.50, 0.4931), tol = 5e-3, label = "pkdata Treatment")
  expect_manual_row_approx(res, "^\\s*Period effect\\s+", c(419.47, 1, 419.47, 0.46, 0.5102), tol = 5e-3, label = "pkdata Period")
  expect_manual_row_approx(res, "^\\s*Residuals\\s+", c(12860.78, 14, 918.63), tol = 5e-3, label = "pkdata Intra Residuals")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(32104.59, 31), tol = 5e-3, label = "pkdata Total")
  expect_manual_row_approx(res, "Omnibus measure of separability of treatment and carryover\\s*=\\s*", c(29.2893), tol = 5e-5, label = "pkdata Separability")
})

test_that("pkcross: Example 4 (nobalance custom model() sequential)", {
  res <- run_manual_example(
    c(
      'use "nobalance.dta", clear',
      "list, sep(4)",
      "pkshape cow seq period1 period2 period3 period4",
      "pkcross outcome, model(block cow|block period|block treat carry) sequential"
    ),
    data = c("nobalance")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Listed input data rows (manual p. 8).
  expect_manual_row_approx(res, "^\\s*1\\.\\s+1\\s+adbe\\s+", c(38.7, 37.4, 34.3, 31.3, 1), tol = 0.05, label = "nobalance row 1")
  expect_manual_row_approx(res, "^\\s*5\\.\\s+1\\s+dafc\\s+", c(32.9, 33.1, 27.5, 25.1, 2), tol = 0.05, label = "nobalance row 5")
  expect_manual_row_approx(res, "^\\s*12\\.\\s+4\\s+cbfe\\s+", c(22.8, 21, 18.6, 16.1, 3), tol = 0.05, label = "nobalance row 12")

  # ANOVA output from model() option (manual p. 9).
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+48")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.9965")
  expect_manual_output_match(res, "Root\\s+MSE\\s+=\\s+\\.740408")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.9903")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(2650.1331, 30, 88.3377701, 161.14, 0.0000), tol = 5e-3, label = "nobalance Model")
  expect_manual_row_approx(res, "^\\s*block\\s+", c(1607.01128, 2, 803.505642, 1465.71, 0.0000), tol = 5e-3, label = "nobalance block")
  expect_manual_row_approx(res, "^\\s*cow\\|block\\s+", c(628.706274, 9, 69.8562527, 127.43, 0.0000), tol = 5e-3, label = "nobalance cow|block")
  expect_manual_row_approx(res, "^\\s*period\\|block\\s+", c(408.031253, 9, 45.3368059, 82.70, 0.0000), tol = 5e-3, label = "nobalance period|block")
  expect_manual_row_approx(res, "^\\s*treat\\s+", c(2.50000057, 5, 0.500000114, 0.91, 0.4964), tol = 5e-3, label = "nobalance treat")
  expect_manual_row_approx(res, "^\\s*carry\\s+", c(3.88428906, 5, 0.776857812, 1.42, 0.2680), tol = 5e-3, label = "nobalance carry")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(9.31945887, 17, 0.548203463), tol = 5e-4, label = "nobalance Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(2659.45256, 47, 56.584097), tol = 5e-4, label = "nobalance Total")
})
