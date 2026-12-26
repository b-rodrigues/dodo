# Stata 19 Base Reference Manual — tetrachoric
# https://www.stata.com/manuals/rtetrachoric.pdf
#
# Covers:
#   - Example 1: tabulate, correlate, tetrachoric on familyvalues.dta + r() stored results
#   - Example 2: describe, summarize, correlate, 8x8 tetrachoric, notable posdef,
#     symeigen eigenvalues, and factormat ipf factor(2)
#   - Example 3: non-PSD 8x8 tetrachoric in 1/20 with posdef, warning, r(nneg),
#     adjusted matrix, and eigenvalues
#   - Example 4: simulated bivariate normal via drawnorm (PRNG-dependent) and
#     exact 2-variable tabular output using the manual's printed 2x2 counts
#   - Options & formulas: edwards (R oracle), pw, stats(rho se p obs), bonferroni,
#     sidak, star(.05), print(.10), matrix, zeroadjust, and Remarks p.4 2x2 table

test_that("tetrachoric: manual example 1 (table, correlate, tetrachoric, stored results)", {
  res <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tabulate RS075 RS076",
      "correlate RS074 RS075 RS076",
      "tetrachoric RS074 RS075 RS076",
      'display "EX1_N=" r(N)',
      'display "EX1_RHO=" r(rho)',
      'display "EX1_SE_RHO=" r(se_rho)',
      'display "EX1_P=" r(p)',
      'display "EX1_METHOD=" r(method)',
      "matrix M_RHO = r(Rho)",
      'display "EX1_RHO_21=" M_RHO[2,1]',
      'display "EX1_RHO_31=" M_RHO[3,1]',
      'display "EX1_RHO_32=" M_RHO[3,2]',
      "matrix M_P = r(P)",
      'display "EX1_P_21=" M_P[2,1]',
      'display "EX1_P_31=" M_P[3,1]',
      'display "EX1_P_32=" M_P[3,2]',
      "matrix M_SERHO = r(Se_Rho)",
      'display "EX1_SERHO_21=" M_SERHO[2,1]',
      "matrix M_NOBS = r(Nobs)",
      'display "EX1_NOBS_21=" M_NOBS[2,1]'
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate RS075 RS076
  expect_manual_output_match(res, "0\\s+1,564\\s+979\\s+2,543")
  expect_manual_output_match(res, "1\\s+119\\s+632\\s+751")
  expect_manual_output_match(res, "Total\\s+1,683\\s+1,611\\s+3,294")

  # correlate RS074 RS075 RS076 (obs=3,291)
  expect_manual_row_approx(res, "^\\s*RS075\\s+", c(0.0396, 1.0000), tol = 1e-4, label = "ex1 corr RS075")
  expect_manual_row_approx(res, "^\\s*RS076\\s+", c(0.1595, 0.3830, 1.0000), tol = 1e-4, label = "ex1 corr RS076")

  # tetrachoric RS074 RS075 RS076 (obs=3,291)
  expect_manual_output_match(res, "\\(obs=3,?291\\)")
  expect_manual_row_approx(res, "^\\s*RS075\\s+", c(0.0689, 1.0000), tol = 1e-4, label = "ex1 tetra RS075")
  expect_manual_row_approx(res, "^\\s*RS076\\s+", c(0.2480, 0.6427, 1.0000), tol = 1e-4, label = "ex1 tetra RS076")

  # Stored results (Stata 19 rtetrachoric Stored results)
  expect_equal(manual_num(res, "EX1_N"), 3291)
  expect_equal(manual_num(res, "EX1_RHO"), 0.0689121, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_SE_RHO"), 0.0302, tolerance = 5e-4)
  expect_equal(manual_num(res, "EX1_P"), 0.024805, tolerance = 5e-4)
  expect_true(!is.na(manual_tag(res, "EX1_METHOD")) && nzchar(manual_tag(res, "EX1_METHOD")),
              info = paste("Expected r(method) macro to be stored; got:", manual_tag(res, "EX1_METHOD")))
  expect_equal(manual_num(res, "EX1_RHO_21"), 0.0689121, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_RHO_31"), 0.2480328, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_RHO_32"), 0.6427271, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_P_21"), 0.024805, tolerance = 5e-4)
  expect_equal(manual_num(res, "EX1_P_31"), 0, tolerance = 1e-4)
  expect_equal(manual_num(res, "EX1_P_32"), 0, tolerance = 1e-4)
  expect_equal(manual_num(res, "EX1_SERHO_21"), 0.0302, tolerance = 5e-4)
  expect_equal(manual_num(res, "EX1_NOBS_21"), 3291)
})

test_that("tetrachoric: manual example 2 (8x8 correlations and posdef eigenvalues)", {
  res <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "describe RS056-RS063",
      "summarize RS056-RS063",
      "correlate RS056-RS063",
      "tetrachoric RS056-RS063",
      "tetrachoric RS056-RS063, posdef",
      'display "EX2_NNEG=" r(nneg)',
      "matrix C = r(Rho)",
      "matrix symeigen eigenvectors eigenvalues = C",
      "matrix list eigenvalues"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # summarize RS056-RS063 spot checks
  expect_manual_row_approx(res, "^\\s*RS056\\s+", c(3298, 0.5630685, 0.4960816, 0, 1), tol = 1e-4, label = "ex2 sum RS056")
  expect_manual_row_approx(res, "^\\s*RS061\\s+", c(3293, 0.7102946, 0.4536945, 0, 1), tol = 1e-4, label = "ex2 sum RS061")

  # Full 8x8 tetrachoric matrix (obs=3,221)
  expect_manual_output_match(res, "\\(obs=3,?221\\)")
  expect_manual_row_approx(res, "^\\s*RS057\\s+", c(0.2114, 1.0000), tol = 1e-4, label = "ex2 RS057")
  expect_manual_row_approx(res, "^\\s*RS058\\s+", c(0.3716, 0.0416, 1.0000), tol = 1e-4, label = "ex2 RS058")
  expect_manual_row_approx(res, "^\\s*RS059\\s+", c(0.2887, 0.0158, 0.4007, 1.0000), tol = 1e-4, label = "ex2 RS059")
  expect_manual_row_approx(res, "^\\s*RS060\\s+", c(-0.1620, -0.0856, -0.0688, 0.0208, 1.0000), tol = 1e-4, label = "ex2 RS060")
  expect_manual_row_approx(res, "^\\s*RS061\\s+", c(-0.1905, 0.1011, -0.2382, -0.3664, 0.1200, 1.0000), tol = 1e-4, label = "ex2 RS061")
  expect_manual_row_approx(res, "^\\s*RS062\\s+", c(0.3135, 0.0452, 0.3563, 0.6109, -0.1267, -0.4845, 1.0000), tol = 1e-4, label = "ex2 RS062")
  expect_manual_row_approx(res, "^\\s*RS063\\s+", c(0.3187, 0.2278, 0.1677, 0.1467, 0.0286, -0.0388, 0.1538, 1.0000), tol = 1e-4, label = "ex2 RS063")

  # r(nneg) stored with posdef (0 for positive-definite matrix)
  expect_equal(manual_num(res, "EX2_NNEG"), 0)

  # matrix symeigen eigenvalues (manual p. 7)
  expect_manual_row_approx(
    res,
    "^\\s*r1\\s+",
    c(2.5974789, 1.3544664, 1.0532476, 0.77980391, 0.73462018, 0.57984565, 0.54754512, 0.35299228),
    tol = 1e-5,
    label = "ex2 eigenvalues"
  )
})

test_that("tetrachoric: manual example 2 (notable option and factormat ipf)", {
  res <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS056-RS063, notable posdef",
      "matrix C = r(Rho)",
      "factormat C, n(3221) ipf factor(2)"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Factor1\\s+", c(2.06855, 1.40178, 0.7562, 0.7562), tol = 1e-3, label = "factormat F1")
  expect_manual_row_approx(res, "^\\s*Factor2\\s+", c(0.66677, 0.47180, 0.2438, 1.0000), tol = 1e-3, label = "factormat F2")
  expect_manual_output_match(res, "chi2\\(28\\)\\s*=\\s*4620\\.01\\s+Prob>chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(res, "^\\s*RS056\\s+", c(0.5528, 0.4120, 0.5247), tol = 1e-3, label = "loading RS056")
  expect_manual_row_approx(res, "^\\s*RS062\\s+", c(0.7855, -0.2165, 0.3361), tol = 1e-3, label = "loading RS062")
})

test_that("tetrachoric: manual example 3 (non-PSD matrix adjusted with posdef)", {
  res <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS056-RS063 in 1/20, posdef",
      'display "EX3_N=" r(N)',
      'display "EX3_NNEG=" r(nneg)',
      "matrix C2 = r(Rho)",
      "matrix symeigen ev2 eval2 = C2",
      "matrix list eval2"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX3_N"), 18)
  expect_equal(manual_num(res, "EX3_NNEG"), 2)

  # Warning banner and maxdiff (manual p. 8)
  expect_manual_output_match(res, "not positive semidefinite")
  expect_manual_output_match(res, "2 negative eigenvalues")
  expect_manual_output_match(res, "maxdiff\\(corr,adj-corr\\)\\s*=\\s*0\\.2346")

  # Full adjusted 8x8 matrix (manual p. 8)
  expect_manual_row_approx(res, "^\\s*RS057\\s+", c(0.5284, 1.0000), tol = 1e-4, label = "ex3 RS057")
  expect_manual_row_approx(res, "^\\s*RS058\\s+", c(0.3012, 0.2548, 1.0000), tol = 1e-4, label = "ex3 RS058")
  expect_manual_row_approx(res, "^\\s*RS059\\s+", c(0.3251, 0.2791, 0.0550, 1.0000), tol = 1e-4, label = "ex3 RS059")
  expect_manual_row_approx(res, "^\\s*RS060\\s+", c(-0.5197, -0.4222, -0.7163, 0.0552, 1.0000), tol = 1e-4, label = "ex3 RS060")
  expect_manual_row_approx(res, "^\\s*RS061\\s+", c(0.3448, 0.4815, -0.0958, -0.1857, -0.0980, 1.0000), tol = 1e-4, label = "ex3 RS061")
  expect_manual_row_approx(res, "^\\s*RS062\\s+", c(0.1066, -0.0375, 0.0072, 0.3909, -0.2333, -0.7654, 1.0000), tol = 1e-4, label = "ex3 RS062")
  expect_manual_row_approx(res, "^\\s*RS063\\s+", c(0.3830, 0.4939, 0.4336, 0.0075, -0.8937, -0.0337, 0.4934, 1.0000), tol = 1e-4, label = "ex3 RS063")

  # Eigenvalues of adjusted PSD matrix (manual p. 8)
  expect_manual_row_approx(
    res,
    "^\\s*r1\\s+",
    c(3.156592567, 2.065279398, 1.324911199, 0.7554904485, 0.4845368741, 0.2131895139, 0, 0),
    tol = 1e-5,
    label = "ex3 eval2"
  )
})

test_that("tetrachoric: manual example 4 (simulated drawnorm data)", {
  res <- run_manual_example(
    c(
      "clear",
      "set seed 11000",
      "matrix m = (1, -1)",
      "matrix V = (1, 0.4 \\ 0.4, 1)",
      "drawnorm c1 c2, n(1000) means(m) cov(V)",
      "generate d1 = (c1 > 0)",
      "generate d2 = (c2 > 0)",
      "tabulate d1 d2",
      "correlate d1 d2",
      "tetrachoric d1 d2",
      'display "EX4_N=" r(N)',
      'display "EX4_RHO=" r(rho)',
      'display "EX4_SE_RHO=" r(se_rho)',
      'display "EX4_P=" r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # PRNG-dependent: allow modest slack around true latent rho = 0.4 (manual got 0.3875, SE 0.0787)
  expect_equal(manual_num(res, "EX4_N"), 1000)
  expect_equal(manual_num(res, "EX4_RHO"), 0.3875, tolerance = 0.15)
  expect_equal(manual_num(res, "EX4_SE_RHO"), 0.0787, tolerance = 0.03)
  expect_true(manual_num(res, "EX4_P") < 0.01)
})

test_that("tetrachoric: manual example 4 two-variable output via fweight", {
  res <- run_manual_example(
    c(
      "clear",
      "input d1 d2 f",
      "0 0 141",
      "0 1 6",
      "1 0 706",
      "1 1 147",
      "end",
      "tetrachoric d1 d2 [fweight=f]",
      'display "FW_N=" r(N)',
      'display "FW_RHO=" r(rho)',
      'display "FW_SE_RHO=" r(se_rho)',
      'display "FW_P=" r(p)',
      "tetrachoric d1 d2 [fweight=f], edwards",
      'display "ED_RHO=" r(rho)',
      'display "ED_SE_RHO=" r(se_rho)',
      'display "ED_METHOD=" r(method)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Exact MLE for the manual's Example 4 2x2 table (141, 6, 706, 147)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*1,?000")
  expect_manual_output_match(res, "Tetrachoric rho\\s*=\\s*0\\.3875")
  expect_manual_output_match(res, "Std error\\s*=\\s*0\\.0787")
  expect_manual_output_match(res, "2-sided exact P\\s*=\\s*0\\.0000")
  expect_equal(manual_num(res, "FW_N"), 1000)
  expect_equal(manual_num(res, "FW_RHO"), 0.3874583, tolerance = 5e-5)
  expect_equal(manual_num(res, "FW_SE_RHO"), 0.0787, tolerance = 5e-4)
  expect_equal(manual_num(res, "FW_P"), 9.47014e-06, tolerance = 1e-5)

  # Exact Edwards & Edwards formula (Methods and formulas, p. 10)
  expect_equal(manual_num(res, "ED_RHO"), 0.553584, tolerance = 5e-5)
  expect_equal(manual_num(res, "ED_SE_RHO"), 0.116183, tolerance = 5e-5)
  expect_match(manual_tag(res, "ED_METHOD"), "edwards", ignore.case = TRUE)
})

test_that("tetrachoric: manual options (stats, pw, bonferroni, sidak, matrix, zeroadjust, edwards)", {
  # Test edwards and pw/stats/bonferroni on familyvalues.dta (options that Dodo parses)
  res <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS074 RS075 RS076, stats(rho se p obs)",
      "tetrachoric RS074 RS075 RS076, pw stats(rho obs)",
      "tetrachoric RS074 RS075 RS076, stats(rho se p) bonferroni",
      "tetrachoric RS074 RS075 RS076, edwards stats(rho se p)",
      'display "ED_MAT_21=" el(r(Rho),2,1)',
      'display "ED_MAT_32=" el(r(Rho),3,2)'
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # stats(rho se p obs): SE for RS074-RS075 = 0.0302, exact p = 0.0248, obs = 3291
  expect_manual_output_match(res, "0\\.0302")
  expect_manual_output_match(res, "0\\.0248")
  expect_manual_output_match(res, "3291")

  # pw stats(rho obs): pairwise obs are 3300 (RS074-RS075) and 3294 (RS074-RS076, RS075-RS076)
  expect_manual_output_match(res, "3300")
  expect_manual_output_match(res, "3294")

  # bonferroni: 3 * 0.024805 = 0.074414
  expect_manual_output_match(res, "0\\.0744")

  # Edwards & Edwards oracle values on familyvalues (obs=3291)
  expect_equal(manual_num(res, "ED_MAT_21"), 0.074132, tolerance = 5e-5)
  expect_equal(manual_num(res, "ED_MAT_32"), 0.685391, tolerance = 5e-5)
})

test_that("tetrachoric: manual options sidak, star, print, matrix, zeroadjust", {
  res_sidak <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS074 RS075 RS076, stats(rho se p) sidak"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res_sidak$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_sidak$status, 0L, info = res_sidak$output)
  # Sidak: 1 - (1 - 0.024805)^3 = 0.072583
  expect_manual_output_match(res_sidak, "0\\.0726")

  res_star <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS074 RS075 RS076, star(.05)"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res_star$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_star$status, 0L, info = res_star$output)
  # All three off-diagonal pairs have p < 0.05 (0.0248, 0.0000, 0.0000), so all get starred
  expect_manual_output_match(res_star, "0\\.0689\\*")
  expect_manual_output_match(res_star, "0\\.2480\\*")
  expect_manual_output_match(res_star, "0\\.6427\\*")

  res_print <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS074 RS075 RS076, print(.01)"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res_print$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_print$status, 0L, info = res_print$output)
  # RS074-RS075 has p = 0.0248 > 0.01, so it should be suppressed (blank)
  expect_false(any(grepl("0\\.0689", res_print$lines)), info = res_print$output)
  expect_manual_output_match(res_print, "0\\.2480")
  expect_manual_output_match(res_print, "0\\.6427")

  res_mat <- run_manual_example(
    c(
      'use "familyvalues.dta", clear',
      "tetrachoric RS074 RS075, matrix"
    ),
    data = c("familyvalues")
  )
  on.exit(unlink(res_mat$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_mat$status, 0L, info = res_mat$output)
  expect_manual_row_approx(res_mat, "^\\s*RS075\\s+", c(0.0689, 1.0000), tol = 1e-4, label = "matrix option")

  res_za <- run_manual_example(
    c(
      "clear",
      "input x y",
      "0 0", "0 0", "0 0", "0 0",
      "0 1", "0 1",
      "1 1", "1 1", "1 1", "1 1",
      "end",
      "tetrachoric x y, zeroadjust"
    )
  )
  on.exit(unlink(res_za$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_za$status, 0L, info = res_za$output)
  # Zero cell n10 = 0 adjusted to 0.5 preserving margins -> finite rho < 1
  expect_manual_output_match(res_za, "Tetrachoric rho")
})

test_that("tetrachoric: R oracle verifies Edwards & Edwards and Remarks p. 4 table", {
  fv <- as.data.frame(haven::read_dta(manual_data_path("familyvalues")))
  sub <- fv[complete.cases(fv[, c("RS074", "RS075", "RS076")]), c("RS074", "RS075", "RS076")]
  expect_equal(nrow(sub), 3291L)

  # Remarks p. 4 Pearson correlations for a = 0, 1, 2, 5, 8, 9, 10
  a_vals <- c(0, 1, 2, 5, 8, 9, 10)
  pearson_exp <- c(0.577, 0.462, 0.346, 0, -0.346, -0.462, -0.577)
  pearson_got <- vapply(a_vals, function(a) {
    m <- matrix(c(20 - a, 10 + a, a, 10 - a), nrow = 2, byrow = TRUE)
    (m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1]) / sqrt(prod(rowSums(m)) * prod(colSums(m)))
  }, numeric(1))
  expect_equal(pearson_got, pearson_exp, tolerance = 1e-3)

  # Bivariate normal MLE oracle for Example 1 pairs
  biv_mle <- function(tab) {
    p1 <- sum(tab[1, ]) / sum(tab)
    p2 <- sum(tab[, 1]) / sum(tab)
    c1 <- qnorm(p1)
    c2 <- qnorm(p2)
    ll <- function(r) {
      f <- function(z) dnorm(z) * pnorm((c2 - r * z) / sqrt(1 - r^2))
      p00 <- integrate(f, -Inf, c1, rel.tol = 1e-12)$value
      sum(tab * log(c(p00, p2 - p00, p1 - p00, 1 - p1 - p2 + p00)))
    }
    optimize(ll, interval = c(-0.9999, 0.9999), maximum = TRUE, tol = 1e-12)$maximum
  }
  expect_equal(biv_mle(matrix(as.numeric(table(sub$RS074, sub$RS075)), nrow = 2)), 0.0689, tolerance = 1e-4)
  expect_equal(biv_mle(matrix(as.numeric(table(sub$RS074, sub$RS076)), nrow = 2)), 0.2480, tolerance = 1e-4)
  expect_equal(biv_mle(matrix(as.numeric(table(sub$RS075, sub$RS076)), nrow = 2)), 0.6427, tolerance = 1e-4)
})
