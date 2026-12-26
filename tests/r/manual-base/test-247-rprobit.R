# Stata 19 Base Reference Manual — probit
# https://www.stata.com/manuals/rprobit.pdf
#
# Covers every runnable offline example command line in the manual:
#   Example 1 (auto.dta, pp. 4–5):
#     use "auto.dta", clear
#     keep make mpg weight foreign
#     describe
#     inspect foreign
#     probit foreign weight mpg
#   Example 2 — Robust standard errors (auto.dta, p. 6):
#     probit foreign weight mpg, vce(robust) nolog
#   Example 3 — Cluster-robust & xtprobit comparison (union.dta, pp. 7–8):
#     use "union.dta", clear
#     probit union age grade not_smsa south##c.year
#     probit union age grade not_smsa south##c.year, vce(cluster id)
#     xtprobit union age grade not_smsa south##c.year, pa
#   Example 4 — Model identification / perfect prediction (repair.dta, p. 10):
#     use "repair.dta", clear
#     tabulate foreign repair
#     probit foreign b3.repair
#   Stored results (pp. 11–12):
#     e(N), e(ll), e(ll_0), e(chi2), e(p), e(r2_p), e(df_m), e(k), e(k_eq),
#     e(k_dv), e(rank), e(converged), e(N_clust), e(N_cdf), e(N_cds),
#     e(cmd), e(depvar), e(title), e(chi2type), e(vce), e(vcetype),
#     e(clustvar), e(b), e(V), e(V_modelbased), e(mns), e(gradient), e(ilog),
#     e(rules), r(table)

test_that("probit Ex 1: describe, inspect, and probit foreign weight mpg (auto.dta, pp. 4–5)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "probit foreign weight mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # describe (p. 4)
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+4")
  expect_manual_output_match(res, "make\\s+str18\\s+%-18s\\s+Make and model")
  expect_manual_output_match(res, "mpg\\s+int\\s+%8\\.0g\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "weight\\s+int\\s+%8\\.0gc\\s+Weight \\(lbs\\.\\)")
  expect_manual_output_match(res, "foreign\\s+byte\\s+%8\\.0g\\s+origin\\s+Car origin")
  expect_manual_output_match(res, "Sorted by:\\s+foreign")
  expect_manual_output_match(res, "Note:\\s+Dataset has changed since last saved\\.")

  # inspect foreign (p. 4)
  expect_manual_output_match(res, "Zero\\s+52\\s+52")
  expect_manual_output_match(res, "Positive\\s+22\\s+22")
  expect_manual_output_match(res, "Total\\s+74\\s+74")
  expect_manual_output_match(res, "\\(2 unique values\\)")
  expect_manual_output_match(res, "foreign is labeled and all values are documented in the label\\.")

  # probit header (p. 5)
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "LR\\s+chi2\\(2\\)\\s*=\\s*", c(36.38), tol = 5e-3, label = "LR chi2(2)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0000), tol = 5e-5, label = "Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-26.844189), tol = 5e-7, label = "Log likelihood")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.4039), tol = 5e-5, label = "Pseudo R2")

  # probit coefficient table (p. 5)
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(-0.0023355, 0.0005661, -4.13, 0.000, -0.003445, -0.0012261),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "weight"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(-0.1039503, 0.0515689, -2.02, 0.044, -0.2050235, -0.0028772),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(8.275464, 2.554142, 3.24, 0.001, 3.269437, 13.28149),
    tol = c(5e-7, 5e-7, 5e-3, 5e-4, 5e-7, 5e-6),
    label = "_cons"
  )
})

test_that("probit Ex 1: stored e() scalars, macros, and matrices (auto.dta, pp. 11–12)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly probit foreign weight mpg",
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_TITLE=" e(title)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_VCE=" e(vce)',
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_LL0=" e(ll_0)',
      'display "E_CHI2=" e(chi2)',
      'display "E_P=" e(p)',
      'display "E_R2P=" e(r2_p)',
      'display "E_DFM=" e(df_m)',
      'display "E_K=" e(k)',
      'display "E_KEQ=" e(k_eq)',
      'display "E_KDV=" e(k_dv)',
      'display "E_RANK=" e(rank)',
      'display "E_CONV=" e(converged)',
      "matrix eb = e(b)",
      "matrix eV = e(V)",
      "matrix rt = r(table)",
      'display "B1=" eb[1,1]',
      'display "B2=" eb[1,2]',
      'display "B3=" eb[1,3]',
      'display "SE1=" sqrt(eV[1,1])',
      'display "SE2=" sqrt(eV[2,2])',
      'display "SE3=" sqrt(eV[3,3])',
      'display "RT_B1=" rt[1,1]',
      'display "RT_SE1=" rt[2,1]',
      'display "RT_Z1=" rt[3,1]',
      'display "RT_LL1=" rt[5,1]',
      'display "RT_UL1=" rt[6,1]',
      "capture matrix list e(mns)",
      'display "MNS_RC=" _rc',
      "capture matrix list e(gradient)",
      'display "GRAD_RC=" _rc',
      "capture matrix list e(ilog)",
      'display "ILOG_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_identical(manual_tag(res, "E_CMD"), "probit")
  expect_identical(manual_tag(res, "E_DEPVAR"), "foreign")
  expect_identical(manual_tag(res, "E_TITLE"), "Probit regression")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "LR")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_LL"), -26.844189, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LL0"), -45.03321, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_CHI2"), 36.38, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_P"), 0.0000, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2P"), 0.4039, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_K"), 3)
  expect_equal(manual_num(res, "E_KEQ"), 1)
  expect_equal(manual_num(res, "E_KDV"), 1)
  expect_equal(manual_num(res, "E_RANK"), 3)
  expect_equal(manual_num(res, "E_CONV"), 1)

  expect_equal(manual_num(res, "B1"), -0.0023355, tolerance = 5e-8)
  expect_equal(manual_num(res, "B2"), -0.1039503, tolerance = 5e-8)
  expect_equal(manual_num(res, "B3"), 8.275464, tolerance = 5e-7)
  expect_equal(manual_num(res, "SE1"), 0.0005661, tolerance = 5e-8)
  expect_equal(manual_num(res, "SE2"), 0.0515689, tolerance = 5e-8)
  expect_equal(manual_num(res, "SE3"), 2.554142, tolerance = 5e-7)

  expect_equal(manual_num(res, "RT_B1"), -0.0023355, tolerance = 5e-8)
  expect_equal(manual_num(res, "RT_SE1"), 0.0005661, tolerance = 5e-8)
  expect_equal(manual_num(res, "RT_Z1"), -4.13, tolerance = 5e-3)
  expect_equal(manual_num(res, "RT_LL1"), -0.003445, tolerance = 5e-7)
  expect_equal(manual_num(res, "RT_UL1"), -0.0012261, tolerance = 5e-8)

  expect_equal(manual_num(res, "MNS_RC"), 0)
  expect_equal(manual_num(res, "GRAD_RC"), 0)
  expect_equal(manual_num(res, "ILOG_RC"), 0)
})

test_that("probit Ex 2: vce(robust) nolog (auto.dta, p. 6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "probit foreign weight mpg, vce(robust) nolog",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_VCE=" e(vce)',
      'display "E_VCETYPE=" e(vcetype)',
      "capture matrix list e(V_modelbased)",
      'display "VMB_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header (p. 6)
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*", c(30.26), tol = 5e-3, label = "Wald chi2(2)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0000), tol = 5e-5, label = "Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+pseudolikelihood\\s*=\\s*", c(-26.844189), tol = 5e-7, label = "Log pseudolikelihood")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.4039), tol = 5e-5, label = "Pseudo R2")
  expect_manual_output_match(res, "^\\s*Robust\\s*$")

  # Coefficient table (p. 6)
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(-0.0023355, 0.0004934, -4.73, 0.000, -0.0033025, -0.0013686),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "robust weight"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(-0.1039503, 0.0593548, -1.75, 0.080, -0.2202836, 0.0123829),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "robust mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(8.275464, 2.539177, 3.26, 0.001, 3.298769, 13.25216),
    tol = c(5e-7, 5e-7, 5e-3, 5e-4, 5e-7, 5e-6),
    label = "robust _cons"
  )

  # Stored e() (pp. 11–12)
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_LL"), -26.844189, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_CHI2"), 30.26, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.4039, tolerance = 5e-5)
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "E_VCE"), "robust")
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
  expect_equal(manual_num(res, "VMB_RC"), 0)
})

test_that("probit Ex 3a: factor interaction model on union.dta (p. 7)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "probit union age grade not_smsa south##c.year",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_LL0=" e(ll_0)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      'display "E_DFM=" e(df_m)',
      "matrix eb = e(b)",
      'display "B_AGE=" eb[1,1]',
      'display "B_GRADE=" eb[1,2]',
      'display "B_NOTSMSA=" eb[1,3]',
      'display "B_SOUTH1=" eb[1,5]',
      'display "B_YEAR=" eb[1,6]',
      'display "B_INTER=" eb[1,8]',
      'display "B_CONS=" eb[1,9]'
    ),
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+26,200")
  expect_manual_row_approx(res, "LR\\s+chi2\\(6\\)\\s*=\\s*", c(639.69), tol = 5e-3, label = "LR chi2(6)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0000), tol = 5e-5, label = "Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-13544.385), tol = 5e-4, label = "Log likelihood")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.0231), tol = 5e-5, label = "Pseudo R2")

  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0118481, 0.0029072, 4.08, 0.000, 0.0061502, 0.017546),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-7),
    label = "union age"
  )
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0267365, 0.0036689, 7.29, 0.000, 0.0195457, 0.0339273),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "union grade"
  )
  expect_manual_row_approx(
    res, "^\\s*not_smsa\\s+",
    c(-0.1293525, 0.0202595, -6.38, 0.000, -0.1690604, -0.0896445),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "union not_smsa"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(-0.8281077, 0.2472219, -3.35, 0.001, -1.312654, -0.3435618),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "union 1.south"
  )
  expect_manual_row_approx(
    res, "^\\s*year\\s+",
    c(-0.0080931, 0.0033469, -2.42, 0.016, -0.0146529, -0.0015333),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "union year"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.south#c\\.year\\s+",
    c(0.0057369, 0.0030917, 1.86, 0.064, -0.0003226, 0.0117965),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "union south#c.year"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.6542487, 0.2007777, -3.26, 0.001, -1.047766, -0.2607316),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "union _cons"
  )

  expect_equal(manual_num(res, "E_N"), 26200)
  expect_equal(manual_num(res, "E_LL"), -13544.385, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_LL0"), -13864.23, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_CHI2"), 639.69, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.0231, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_DFM"), 6)
})

test_that("probit Ex 3b: vce(cluster id) on union.dta (p. 8)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "probit union age grade not_smsa south##c.year, vce(cluster id)",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      'display "E_NCLUST=" e(N_clust)',
      'display "E_CLUSTVAR=" e(clustvar)',
      'display "E_VCE=" e(vce)',
      'display "E_CHI2TYPE=" e(chi2type)'
    ),
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+26,200")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(6\\)\\s*=\\s*", c(166.53), tol = 5e-3, label = "cluster Wald chi2(6)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0000), tol = 5e-5, label = "cluster Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+pseudolikelihood\\s*=\\s*", c(-13544.385), tol = 5e-4, label = "cluster Log pseudolikelihood")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.0231), tol = 5e-5, label = "cluster Pseudo R2")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 4,434 clusters in idcode\\)")
  expect_manual_output_match(res, "^\\s*Robust\\s*$")

  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0118481, 0.0056625, 2.09, 0.036, 0.0007499, 0.0229463),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "cluster age"
  )
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0267365, 0.0078124, 3.42, 0.001, 0.0114244, 0.0420486),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "cluster grade"
  )
  expect_manual_row_approx(
    res, "^\\s*not_smsa\\s+",
    c(-0.1293525, 0.0403885, -3.20, 0.001, -0.2085125, -0.0501925),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "cluster not_smsa"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(-0.8281077, 0.3201584, -2.59, 0.010, -1.455607, -0.2006089),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "cluster 1.south"
  )
  expect_manual_row_approx(
    res, "^\\s*year\\s+",
    c(-0.0080931, 0.0060829, -1.33, 0.183, -0.0200153, 0.0038292),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "cluster year"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.south#c\\.year\\s+",
    c(0.0057369, 0.0040133, 1.43, 0.153, -0.002129, 0.0136029),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "cluster south#c.year"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.6542487, 0.3485976, -1.88, 0.061, -1.337487, 0.02899),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-6),
    label = "cluster _cons"
  )

  expect_equal(manual_num(res, "E_N"), 26200)
  expect_equal(manual_num(res, "E_LL"), -13544.385, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_CHI2"), 166.53, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.0231, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_NCLUST"), 4434)
  expect_identical(manual_tag(res, "E_CLUSTVAR"), "idcode")
  expect_identical(manual_tag(res, "E_VCE"), "cluster")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
})

test_that("probit Ex 3c: xtprobit, pa comparison on union.dta (p. 8)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "xtprobit union age grade not_smsa south##c.year, pa"
    ),
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+26,200")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(6\\)\\s*=\\s*", c(242.57), tol = 5e-3, label = "xtprobit Wald chi2(6)")
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0089699, 0.0053208, 1.69, 0.092, -0.0014586, 0.0193985),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "xtprobit age"
  )
  expect_manual_row_approx(
    res, "^\\s*grade\\s+",
    c(0.0333174, 0.0062352, 5.34, 0.000, 0.0210966, 0.0455382),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "xtprobit grade"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.8670997, 0.294771, -2.94, 0.003, -1.44484, -0.2893592),
    tol = c(5e-8, 5e-7, 5e-3, 5e-4, 5e-6, 5e-8),
    label = "xtprobit _cons"
  )
})

test_that("probit Ex 4: perfect prediction detection on repair.dta (p. 10)", {
  res <- run_manual_example(
    c(
      'use "repair.dta", clear',
      "tabulate foreign repair",
      "probit foreign b3.repair",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_LL0=" e(ll_0)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      'display "E_DFM=" e(df_m)',
      'display "E_NCDF=" e(N_cdf)',
      'display "E_NCDS=" e(N_cds)',
      "capture matrix list e(rules)",
      'display "RULES_RC=" _rc'
    ),
    data = c("repair")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate foreign repair (p. 10)
  expect_manual_row_approx(res, "^\\s*Domestic\\s+", c(10, 27, 9, 46), tol = 0, label = "tab Domestic")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(0, 3, 9, 12), tol = 0, label = "tab Foreign")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(10, 30, 18, 58), tol = 0, label = "tab Total")

  # Perfect prediction note (p. 10)
  expect_manual_output_match(res, "note:\\s+1\\.repair\\s+!=\\s+0\\s+predicts\\s+failure\\s+perfectly;")
  expect_manual_output_match(res, "1\\.repair\\s+omitted\\s+and\\s+10\\s+obs\\s+not\\s+used\\.")

  # probit header (p. 10)
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+48")
  expect_manual_row_approx(res, "LR\\s+chi2\\(1\\)\\s*=\\s*", c(9.53), tol = 5e-3, label = "repair LR chi2(1)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0020), tol = 5e-5, label = "repair Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-22.229138), tol = 5e-7, label = "repair LL")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.1765), tol = 5e-5, label = "repair Pseudo R2")

  # Coefficient table (p. 10)
  expect_manual_output_match(res, "^\\s*1\\s+0\\s+\\(empty\\)")
  expect_manual_row_approx(
    res, "^\\s*2\\s+",
    c(-1.281552, 0.4297326, -2.98, 0.003, -2.123812, -0.4392911),
    tol = c(5e-7, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "repair 2"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0, 0.295409, 0.00, 1.000, -0.578991, 0.578991),
    tol = c(1e-12, 5e-7, 5e-3, 5e-4, 5e-7, 5e-7),
    label = "repair _cons"
  )

  # Stored e() (pp. 11–12)
  expect_equal(manual_num(res, "E_N"), 48)
  expect_equal(manual_num(res, "E_LL"), -22.229138, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LL0"), -26.992087, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_CHI2"), 9.53, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.1765, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_DFM"), 1)
  expect_equal(manual_num(res, "E_NCDF"), 10)
  expect_equal(manual_num(res, "E_NCDS"), 0)
  expect_equal(manual_num(res, "RULES_RC"), 0)
})
