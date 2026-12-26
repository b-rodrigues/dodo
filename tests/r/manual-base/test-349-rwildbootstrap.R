# Stata 19 Base Reference Manual — wildbootstrap
# https://www.stata.com/manuals/rwildbootstrap.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 — Simple regression on wagework.dta (pp. 4–5):
#     use "wagework.dta"
#     wildbootstrap regress wage tenure, cluster(personid) rseed(12345)
#     wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)
#     wildboot (replay, p. 5)
#     regress (replay, p. 5)
#     Stored e() and r(table) results (p. 11)
#   Example 2 — Small number of clusters with varying sizes on nlsw88.dta (p. 6):
#     use "nlsw88.dta"
#     wildbootstrap regress wage tenure, cluster(industry) rseed(12345)
#   Example 3 — Small number of clusters with more regressors on nlsw88.dta (p. 7):
#     wildbootstrap regress wage c.tenure##c.ttl_exp ib0.collgrad ib0.union, cluster(industry) rseed(12345)
#   Example 4 — Linear regression with absorbing indicators on nlsw88.dta (p. 8):
#     wildbootstrap areg wage c.tenure##c.ttl_exp ib0.collgrad ib0.union,
#       absorb(occupation) cluster(industry) rseed(12345)
#       test((tenure=ttl_exp) (1.collgrad-1.union=1)) reps(1250)
#   Example 5 — Fixed-effects linear regression with panels on nlsw88.dta (p. 10):
#     xtset industry
#     wildbootstrap xtreg wage c.tenure##c.ttl_exp i.collgrad i.union,
#       rseed(12345) coef(ten ttl ten#ttl) errorweight(normal) ptype(symmetric)
#
# Note on tolerances: point estimates, t-statistics, sample/cluster counts, and
# cluster-size summaries are deterministic and checked tightly against the manual.
# Bootstrap p-values and CIs allow honest modest slack for PRNG stream differences
# (documented inline per example).

section_res_wb <- function(res, start_tag, end_tag = NULL) {
  start_idx <- grep(paste0("^", start_tag, "$"), res$lines)
  expect_true(length(start_idx) >= 1L, info = paste("Missing section marker:", start_tag))
  if (length(start_idx) == 0L) return(res)
  s <- start_idx[[1]] + 1L
  if (!is.null(end_tag)) {
    end_idx <- grep(paste0("^", end_tag, "$"), res$lines)
    end_idx <- end_idx[end_idx > s]
    e <- if (length(end_idx) >= 1L) end_idx[[1]] - 1L else length(res$lines)
  } else {
    e <- length(res$lines)
  }
  out <- res
  out$lines <- if (s <= e) res$lines[s:e] else character()
  out$output <- paste(out$lines, collapse = "\n")
  out
}

test_that("wildbootstrap: Example 1 — wagework.dta equal, symmetric, replay, regress, and stored e()/r() (pp. 4–5, 11)", {
  res <- run_manual_example(
    c(
      'use "wagework.dta", clear',
      'display "===EX1_EQ==="',
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345)",
      'display "EQ_NCLUST=" e(N_clust)',
      'display "EQ_REPS=" e(N_wbreps)',
      'display "EQ_BLOCK=" e(wb_block)',
      'display "EQ_NCNS=" e(n_wbcns)',
      'display "EQ_MINC=" e(min_c)',
      'display "EQ_MAXC=" e(max_c)',
      'display "EQ_AVGC=" e(avg_c)',
      'display "EQ_CMD0=" e(cmd0)',
      'display "EQ_STAT=" e(wb_stat)',
      'display "EQ_WT=" e(wb_weight)',
      'display "EQ_PTYPE=" e(wb_ptype)',
      'display "EQ_LVL=" e(wb_level)',
      'display "EQ_CISTOP=" e(wb_cistop)',
      'display "EQ_CLUST=" e(clustvar)',
      'display "EQ_WBOOT_R=" rowsof(e(wboot))',
      'display "EQ_WBOOT_C=" colsof(e(wboot))',
      'display "EQ_PCI_R=" rowsof(e(wb_pci))',
      'display "EQ_CNS_R=" rowsof(e(wb_Cns))',
      'display "EQ_RTAB_R=" rowsof(r(table))',
      'display "EQ_RTAB_C=" colsof(r(table))',
      'display "===EX1_SYM==="',
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)",
      'display "SYM_PTYPE=" e(wb_ptype)',
      'display "===EX1_REG==="',
      "regress",
      'display "===EX1_WBREPLAY==="',
      "wildboot",
      'display "===EX1_END==="'
    ),
    data = c("wagework")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # --- equal-tailed WCB (p. 4) ---
  s_eq <- section_res_wb(res, "===EX1_EQ===", "===EX1_SYM===")
  expect_manual_output_match(s_eq, "Performing\\s+1,000\\s+replications\\s+for\\s+p-value\\s+for\\s+tenure\\s+=\\s+0\\s+\\.\\.\\.")
  expect_manual_output_match(s_eq, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(s_eq, "Linear\\s+regression\\s+Number\\s+of\\s+clusters\\s*=\\s*589")
  expect_manual_output_match(s_eq, "Cluster variable:\\s*personid")
  expect_manual_output_match(s_eq, "Error weight:\\s*Rademacher")
  expect_manual_output_match(s_eq, "min\\s*=\\s*1")
  expect_manual_output_match(s_eq, "avg\\s*=\\s*3\\.3")
  expect_manual_output_match(s_eq, "max\\s*=\\s*4")
  expect_manual_output_match(s_eq, "Estimate\\s+t\\s+p-value\\s+\\[95% conf\\. interval\\]")
  # Deterministic estimate and t statistic (tight tolerance)
  expect_manual_row_approx(s_eq, "tenure = 0\\s+", c(0.7807403, 27.19), tol = 5e-3, label = "ex1 eq est/t")
  # PRNG-dependent p-value and CI: modest slack for RNG stream differences
  expect_manual_row_approx(s_eq, "tenure = 0\\s+", c(0.7807403, 27.19, 0.000, 0.7209754, 0.8368386), tol = 0.01, label = "ex1 eq ci")

  # Stored e() and r(table) (p. 11)
  expect_equal(manual_num(res, "EQ_NCLUST"), 589)
  expect_equal(manual_num(res, "EQ_REPS"), 1000)
  expect_equal(manual_num(res, "EQ_BLOCK"), 1000)
  expect_equal(manual_num(res, "EQ_NCNS"), 1)
  expect_equal(manual_num(res, "EQ_MINC"), 1)
  expect_equal(manual_num(res, "EQ_MAXC"), 4)
  expect_equal(manual_num(res, "EQ_AVGC"), 1928 / 589, tolerance = 0.05)
  expect_identical(manual_tag(res, "EQ_CMD0"), "wildbootstrap")
  expect_identical(manual_tag(res, "EQ_STAT"), "t")
  expect_identical(manual_tag(res, "EQ_WT"), "rademacher")
  expect_identical(manual_tag(res, "EQ_PTYPE"), "equal")
  expect_identical(manual_tag(res, "EQ_LVL"), "95")
  expect_identical(manual_tag(res, "EQ_CISTOP"), "largest")
  expect_identical(manual_tag(res, "EQ_CLUST"), "personid")
  expect_equal(manual_num(res, "EQ_WBOOT_R"), 1)
  expect_true(is.finite(manual_num(res, "EQ_WBOOT_C")) && manual_num(res, "EQ_WBOOT_C") >= 5)
  expect_equal(manual_num(res, "EQ_PCI_R"), 1)
  expect_equal(manual_num(res, "EQ_CNS_R"), 1)
  expect_true(is.finite(manual_num(res, "EQ_RTAB_R")) && manual_num(res, "EQ_RTAB_R") >= 5)
  expect_equal(manual_num(res, "EQ_RTAB_C"), 1)

  # --- symmetric WCB (p. 5) ---
  s_sym <- section_res_wb(res, "===EX1_SYM===", "===EX1_REG===")
  expect_manual_output_match(s_sym, "Estimate\\s+t\\s+P>\\|t\\|\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(s_sym, "tenure = 0\\s+", c(0.7807403, 27.19), tol = 5e-3, label = "ex1 sym est/t")
  # PRNG-dependent p-value and CI: modest slack for RNG stream differences
  expect_manual_row_approx(s_sym, "tenure = 0\\s+", c(0.7807403, 27.19, 0.000, 0.7240502, 0.8399896), tol = 0.01, label = "ex1 sym ci")
  expect_identical(manual_tag(res, "SYM_PTYPE"), "symmetric")

  # --- regress replay (p. 5) ---
  s_reg <- section_res_wb(res, "===EX1_REG===", "===EX1_WBREPLAY===")
  expect_manual_output_match(s_reg, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(s_reg, "F\\(1,\\s*588\\)\\s+=\\s+739\\.36")
  expect_manual_output_match(s_reg, "Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(s_reg, "R-squared\\s+=\\s+0\\.4212")
  expect_manual_output_match(s_reg, "Root MSE\\s+=\\s+3\\.5097")
  expect_manual_output_match(s_reg, "\\(Std\\. err\\. adjusted for 589 clusters in personid\\)")
  expect_manual_output_match(s_reg, "tenure\\s+\\.7807403\\s+\\.028713\\s+27\\.19\\s+0\\.000\\s+\\.7243477\\s+\\.8371328")
  expect_manual_output_match(s_reg, "_cons\\s+20\\.89884\\s+\\.2135686\\s+97\\.86\\s+0\\.000\\s+20\\.47939\\s+21\\.31829")

  # --- wildboot replay (p. 5) ---
  s_rep <- section_res_wb(res, "===EX1_WBREPLAY===", "===EX1_END===")
  expect_manual_output_match(s_rep, "Wild\\s+cluster\\s+bootstrap")
  expect_manual_row_approx(s_rep, "tenure = 0\\s+", c(0.7807403, 27.19), tol = 5e-3, label = "wildboot replay")
})

test_that("wildbootstrap: Example 2 — small cluster count on nlsw88.dta (p. 6)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "wildbootstrap regress wage tenure, cluster(industry) rseed(12345)",
      'display "EX2_NCLUST=" e(N_clust)',
      'display "EX2_MINC=" e(min_c)',
      'display "EX2_MAXC=" e(max_c)',
      'display "EX2_AVGC=" e(avg_c)'
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+2,217")
  expect_manual_output_match(res, "Number\\s+of\\s+clusters\\s*=\\s*12")
  expect_manual_output_match(res, "Cluster variable:\\s*industry")
  expect_manual_output_match(res, "min\\s*=\\s*4")
  expect_manual_output_match(res, "avg\\s*=\\s*184\\.8")
  expect_manual_output_match(res, "max\\s*=\\s*817")
  expect_manual_row_approx(res, "tenure = 0\\s+", c(0.1830716, 6.95), tol = 5e-3, label = "ex2 est/t")
  # PRNG-dependent p-value and CI: modest slack for RNG stream differences (only 12 clusters)
  expect_manual_row_approx(res, "tenure = 0\\s+", c(0.1830716, 6.95, 0.000, 0.1274023, 0.3258156), tol = 0.03, label = "ex2 ci")
  expect_equal(manual_num(res, "EX2_NCLUST"), 12)
  expect_equal(manual_num(res, "EX2_MINC"), 4)
  expect_equal(manual_num(res, "EX2_MAXC"), 817)
  expect_equal(manual_num(res, "EX2_AVGC"), 2217 / 12, tolerance = 0.1)
})

test_that("wildbootstrap: Example 3 — interactions and factor vars on nlsw88.dta (p. 7)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "wildbootstrap regress wage c.tenure##c.ttl_exp ib0.collgrad ib0.union, cluster(industry) rseed(12345)",
      'display "EX3_NCNS=" e(n_wbcns)'
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,855")
  expect_manual_output_match(res, "Number\\s+of\\s+clusters\\s*=\\s*12")
  expect_manual_output_match(res, "min\\s*=\\s*2")
  expect_manual_output_match(res, "avg\\s*=\\s*154\\.6")
  expect_manual_output_match(res, "max\\s*=\\s*717")
  expect_equal(manual_num(res, "EX3_NCNS"), 5)
  # Exact deterministic estimates and t-statistics
  expect_manual_row_approx(res, "^\\s*tenure = 0\\s+", c(0.204166, 2.81), tol = 5e-3, label = "ex3 tenure est/t")
  expect_manual_row_approx(res, "^\\s*ttl_exp = 0\\s+", c(0.3025249, 11.72), tol = 5e-3, label = "ex3 ttl_exp est/t")
  expect_manual_row_approx(res, "c\\.tenure#c\\.ttl_exp = 0\\s+", c(-0.0097942, -2.76), tol = 5e-3, label = "ex3 inter est/t")
  expect_manual_row_approx(res, "1\\.collgrad = 0\\s+", c(3.077377, 7.59), tol = 5e-3, label = "ex3 collgrad est/t")
  expect_manual_row_approx(res, "1\\.union = 0\\s+", c(0.9114564, 2.31), tol = 5e-3, label = "ex3 union est/t")
  # PRNG-dependent p-values & CIs (modest slack for 12-cluster RNG stream differences)
  expect_manual_row_approx(res, "^\\s*tenure = 0\\s+", c(0.204166, 2.81, 0.026, 0.0729495, 0.4699121), tol = 0.05, label = "ex3 tenure ci")
  expect_manual_row_approx(res, "^\\s*ttl_exp = 0\\s+", c(0.3025249, 11.72, 0.004, 0.2566267, 0.4110114), tol = 0.05, label = "ex3 ttl_exp ci")
  expect_manual_row_approx(res, "c\\.tenure#c\\.ttl_exp = 0\\s+", c(-0.0097942, -2.76, 0.046, -0.022061, -0.0003651), tol = 0.02, label = "ex3 inter ci")
  expect_manual_row_approx(res, "1\\.collgrad = 0\\s+", c(3.077377, 7.59, 0.034, 1.662277, 5.218396), tol = 0.5, label = "ex3 collgrad ci")
  expect_manual_row_approx(res, "1\\.union = 0\\s+", c(0.9114564, 2.31, 0.040, 0.1060322, 2.470924), tol = 0.3, label = "ex3 union ci")
})

test_that("wildbootstrap: Example 4 — areg absorb(occupation) with test() and reps(1250->1280) on nlsw88.dta (p. 8)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "wildbootstrap areg wage c.tenure##c.ttl_exp ib0.collgrad ib0.union, absorb(occupation) cluster(industry) rseed(12345) test((tenure=ttl_exp) (1.collgrad-1.union=1)) reps(1250)",
      'display "EX4_REPS=" e(N_wbreps)',
      'display "EX4_NCNS=" e(n_wbcns)'
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "setting repetitions to 1,280")
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,851")
  expect_manual_output_match(res, "Linear regression, absorbing indicators\\s+Number of clusters\\s*=\\s*12")
  expect_manual_output_match(res, "min\\s*=\\s*2")
  expect_manual_output_match(res, "avg\\s*=\\s*154\\.2")
  expect_manual_output_match(res, "max\\s*=\\s*717")
  expect_equal(manual_num(res, "EX4_REPS"), 1280)
  expect_equal(manual_num(res, "EX4_NCNS"), 2)
  # Deterministic linear-combination estimates and t-statistics
  expect_manual_row_approx(res, "tenure - ttl_exp = 0\\s+", c(-0.0391243, -0.71), tol = 5e-3, label = "ex4 c1 est/t")
  expect_manual_row_approx(res, "1\\.collgrad - 1\\.union = 1\\s+", c(1.356332, 0.77), tol = 5e-3, label = "ex4 c2 est/t")
  # PRNG-dependent p-values & CIs (modest slack for 12-cluster RNG stream differences)
  expect_manual_row_approx(res, "tenure - ttl_exp = 0\\s+", c(-0.0391243, -0.71, 0.517, -0.1915527, 0.1495055), tol = 0.08, label = "ex4 c1 ci")
  expect_manual_row_approx(res, "1\\.collgrad - 1\\.union = 1\\s+", c(1.356332, 0.77, 0.395, -0.1882941, 3.913359), tol = 0.5, label = "ex4 c2 ci")
})

test_that("wildbootstrap: Example 5 — xtreg fixed effects with coef(), errorweight(normal), ptype(symmetric) on nlsw88.dta (p. 10)", {
  res <- run_manual_example(
    c(
      'use "nlsw88.dta", clear',
      "xtset industry",
      "wildbootstrap xtreg wage c.tenure##c.ttl_exp i.collgrad i.union, rseed(12345) coef(ten ttl ten#ttl) errorweight(normal) ptype(symmetric)",
      'display "EX5_WT=" e(wb_weight)',
      'display "EX5_PTYPE=" e(wb_ptype)',
      'display "EX5_CLUST=" e(clustvar)',
      'display "EX5_NCNS=" e(n_wbcns)'
    ),
    data = c("nlsw88")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Panel variable:\\s+industry\\s+\\(unbalanced\\)")
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,855")
  expect_manual_output_match(res, "Fixed-effects linear regression\\s+Number of clusters\\s*=\\s*12")
  expect_manual_output_match(res, "Cluster variable:\\s*industry")
  expect_manual_output_match(res, "Error weight:\\s*Normal")
  expect_manual_output_match(res, "P>\\|t\\|")
  expect_identical(manual_tag(res, "EX5_WT"), "normal")
  expect_identical(manual_tag(res, "EX5_PTYPE"), "symmetric")
  expect_identical(manual_tag(res, "EX5_CLUST"), "industry")
  expect_equal(manual_num(res, "EX5_NCNS"), 3)
  # Deterministic estimates and t-statistics
  expect_manual_row_approx(res, "^\\s*tenure = 0\\s+", c(0.2026682, 2.95), tol = 5e-3, label = "ex5 tenure est/t")
  expect_manual_row_approx(res, "^\\s*ttl_exp = 0\\s+", c(0.2716375, 11.59), tol = 5e-3, label = "ex5 ttl_exp est/t")
  expect_manual_row_approx(res, "c\\.tenure#c\\.ttl_exp = 0\\s+", c(-0.0104125, -2.55), tol = 5e-3, label = "ex5 inter est/t")
  # PRNG-dependent p-values & CIs (modest slack for normal weights / 12 clusters)
  expect_manual_row_approx(res, "^\\s*tenure = 0\\s+", c(0.2026682, 2.95, 0.024, 0.0555676, 0.3753468), tol = 0.05, label = "ex5 tenure ci")
  expect_manual_row_approx(res, "^\\s*ttl_exp = 0\\s+", c(0.2716375, 11.59, 0.000, 0.2227054, 0.3372929), tol = 0.05, label = "ex5 ttl_exp ci")
  expect_manual_row_approx(res, "c\\.tenure#c\\.ttl_exp = 0\\s+", c(-0.0104125, -2.55, 0.046, -0.0201336, -0.0003384), tol = 0.02, label = "ex5 inter ci")
})
