# Stata 19 Base Reference Manual — rwgen
# https://www.stata.com/manuals/rrwgen.pdf
#
# Example 1 (pp. 3-5): Generate replicate weights for bootstrap (auto.dta)
#   use "auto.dta", clear
#   rwgen bsample freq_, reps(100) rseed(20)
#   list freq_1-freq_5 in 1/10
#   quietly summarize freq_1
#   display r(sum)
#   bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign
#   regress price weight i.foreign [fweight=freq_1]
#
# Example 2 (p. 5): Adjust sample size
#   use "auto.dta", clear
#   rwgen bsample frq_, reps(1) size(10)
#   quietly summarize frq_1
#   display r(sum)
#
# Example 3 (pp. 5-6): Resample clusters (bsample2.dta)
#   use "bsample2.dta", clear
#   tabulate group
#   rwgen bsample fc_, reps(5) cluster(group)
#   list group fc_1-fc_5 if group == "B"
#
# Example 4 (p. 6): Stratified samples with unequal sizes (auto.dta)
#   use "auto.dta", clear
#   generate nsamp = cond(foreign,10,5)
#   rwgen bsample fs_, reps(1) strata(foreign) size(nsamp)
#   tabulate foreign [fweight=fs_1]
#
# Example 5 (p. 7): Matched case-control data with idcluster() (lowbirth2.dta)
#   use "lowbirth2.dta", clear
#   rwgen bsample frq_, reps(50) rseed(1) cluster(pairid) idcluster(newpairid)
#   bootstrap ratio=exp(_b[smoke]-_b[ptd]), fweights(frq_1-frq_50): clogit low lwt smoke ptd ht ui i.race, group(newpairid)
#
# Example 6 (pp. 7-8): Bayesian bootstrap (auto.dta)
#   use "auto.dta", clear
#   rwgen bayes ival1_, reps(100) rseed(20)
#   summarize ival1_1
#   display r(sum)
#   bootstrap, iweights(ival1_1-ival1_100): regress mpg weight foreign
#
# Example 7 (pp. 8-9): Changing prior power specification in Bayesian bootstrap
#   generate double prior_l2 = runiform(5, 15)
#   rwgen bayes ival2_, reps(100) priorpowers(prior_l2)
#   mata: variance(st_data(1, "ival1_1-ival1_100")')
#   mata: variance(st_data(1, "ival2_1-ival2_100")')
#   bootstrap, iweights(ival2_1-ival2_100): regress mpg weight foreign
#
# Example 8 (pp. 9-10): Influence of uniqueness on posterior importance weights
#   rwgen bayes uiv_, reps(1) id(foreign)
#   by foreign: summarize uiv_1
#
# Stored results (p. 10):
#   rwgen bsample: r(N), r(N_reps), r(N_strata), r(N_clust), r(method), r(stub),
#     r(rngstate), r(size), r(strata), r(cluster), r(idcluster), r(newvarlist)
#   rwgen bayes: r(N), r(N_reps), r(method), r(stub), r(rngstate), r(id),
#     r(priorpowers), r(newvarlist)

test_that("rwgen Ex 1: bsample replicate weights and bootstrap (auto.dta)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bsample freq_, reps(100) rseed(20)",
      "list freq_1-freq_5 in 1/10",
      "quietly summarize freq_1",
      "display r(sum)",
      "bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign",
      "regress price weight i.foreign [fweight=freq_1]"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*1\\.\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "^\\s*10\\.\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "^74$")
  # Observed coefficients are deterministic (independent of RNG stream)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.320737), tol = 5e-4, label = "ex1 obs weight")
  expect_manual_row_approx(res, "^\\s*(Foreign|1\\.foreign)\\s+", c(3637.001), tol = 5e-3, label = "ex1 obs foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-4942.844), tol = 5e-3, label = "ex1 obs _cons")
  # Approx: replicate frequency weights depend on Stata's proprietary RNG stream;
  # check bootstrap SE/Wald and single-replicate fweight regression stay in the right range.
  expect_manual_row_approx(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*", c(50.08), rel_tol = 0.35, label = "ex1 wald")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.320737, 0.493339, 6.73, 0.000), rel_tol = 0.25, tol = 0.05, label = "ex1 bs weight")
  expect_manual_row_approx(res, "^\\s*(Foreign|1\\.foreign)\\s+", c(3637.001, 584.5176, 6.22, 0.000), rel_tol = 0.30, tol = 0.05, label = "ex1 bs foreign")
  expect_manual_row_approx(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*", c(42.81), rel_tol = 0.35, label = "ex1 fw F")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.377376, 0.3677504, 9.18, 0.000), rel_tol = 0.35, tol = 0.05, label = "ex1 fw weight")
})

test_that("rwgen Ex 2: adjust sample size with size(10)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bsample frq_, reps(1) size(10)",
      "quietly summarize frq_1",
      "display r(sum)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^10\\s*$")
})

test_that("rwgen Ex 3: resample clusters (bsample2.dta)", {
  res <- run_manual_example(
    c(
      'use "bsample2.dta", clear',
      "tabulate group",
      "rwgen bsample fc_, reps(5) cluster(group)",
      'list group fc_1-fc_5 if group == "B"'
    ),
    data = c("bsample2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # tabulate group (p. 5)
  expect_manual_row_approx(res, "^\\s*A\\s+", c(15, 19.74, 19.74), tol = 0.01, label = "ex3 tab A")
  expect_manual_row_approx(res, "^\\s*B\\s+", c(10, 13.16, 32.89), tol = 0.01, label = "ex3 tab B")
  expect_manual_row_approx(res, "^\\s*C\\s+", c(11, 14.47, 47.37), tol = 0.01, label = "ex3 tab C")
  expect_manual_row_approx(res, "^\\s*D\\s+", c(11, 14.47, 61.84), tol = 0.01, label = "ex3 tab D")
  expect_manual_row_approx(res, "^\\s*E\\s+", c(29, 38.16, 100.00), tol = 0.01, label = "ex3 tab E")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(76, 100.00), tol = 0.01, label = "ex3 tab Total")

  # All 10 rows of cluster B must have identical integer counts within each replicate column
  b_rows <- grep("^\\s*(1[6-9]|2[0-5])\\.\\s+B\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+", res$lines, value = TRUE, perl = TRUE)
  expect_equal(length(b_rows), 10L, info = res$output)
  if (length(b_rows) == 10L) {
    vals <- do.call(rbind, lapply(b_rows, function(ln) {
      as.integer(strsplit(trimws(sub("^\\s*[0-9]+\\.\\s+B\\s+", "", ln)), "\\s+")[[1]])
    }))
    expect_equal(nrow(unique(vals)), 1L, info = paste("Cluster B weights must be constant within cluster\n", res$output))
  }
})

test_that("rwgen Ex 4: stratified samples with unequal sizes (auto.dta)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate nsamp = cond(foreign,10,5)",
      "rwgen bsample fs_, reps(1) strata(foreign) size(nsamp)",
      "tabulate foreign [fweight=fs_1]"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Domestic\\s+", c(5, 33.33, 33.33), tol = 0.01, label = "ex4 Domestic")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(10, 66.67, 100.00), tol = 0.01, label = "ex4 Foreign")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(15, 100.00), tol = 0.01, label = "ex4 Total")
})

test_that("rwgen Ex 5: cluster + idcluster() with clogit bootstrap (lowbirth2.dta)", {
  res <- run_manual_example(
    c(
      'use "lowbirth2.dta", clear',
      "rwgen bsample frq_, reps(50) rseed(1) cluster(pairid) idcluster(newpairid)",
      "bootstrap ratio=exp(_b[smoke]-_b[ptd]), fweights(frq_1-frq_50): clogit low lwt smoke ptd ht ui i.race, group(newpairid)"
    ),
    data = c("lowbirth2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+112")
  expect_manual_output_match(res, "Replications\\s+=\\s+50")
  # Observed ratio is deterministic
  expect_manual_row_approx(res, "^\\s*ratio\\s+", c(0.6654095), tol = 5e-4, label = "ex5 obs ratio")
  # Approx: RNG stream differs for bootstrap SE (manual: 1.156848)
  expect_manual_row_approx(res, "^\\s*ratio\\s+", c(0.6654095, 1.156848), rel_tol = 0.40, tol = 0.01, label = "ex5 bs ratio SE")
})

test_that("rwgen Ex 6: Bayesian bootstrap and bootstrap, iweights() (auto.dta)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bayes ival1_, reps(100) rseed(20)",
      "summarize ival1_1",
      "display r(sum)",
      'display "BSUM=" r(sum)',
      'display "BMEAN=" r(mean)',
      'display "BMIN=" r(min)',
      'display "BMAX=" r(max)',
      "bootstrap, iweights(ival1_1-ival1_100): regress mpg weight foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # Bayesian bootstrap weights must lie in [0, 1] and sum to 1 (mean = 1/74)
  expect_equal(manual_num(res, "BSUM"), 1, tolerance = 1e-4)
  expect_equal(manual_num(res, "BMEAN"), 1 / 74, tolerance = 1e-4)
  expect_true(is.finite(manual_num(res, "BMIN")) && manual_num(res, "BMIN") >= 0)
  expect_true(is.finite(manual_num(res, "BMAX")) && manual_num(res, "BMAX") <= 1)

  # bootstrap, iweights() must succeed and match deterministic observed estimates
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "R-squared\\s*=\\s*", c(0.6627), tol = 1e-4, label = "ex6 R2")
  expect_manual_row_approx(res, "Adj\\s+R-squared\\s*=\\s*", c(0.6532), tol = 1e-4, label = "ex6 adj R2")
  expect_manual_row_approx(res, "Root\\s+MSE\\s*=\\s*", c(3.4071), tol = 5e-4, label = "ex6 RMSE")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0065879), tol = 1e-5, label = "ex6 obs weight")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-1.650029), tol = 1e-4, label = "ex6 obs foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(41.6797), tol = 5e-4, label = "ex6 obs _cons")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*", c(169.45), rel_tol = 0.35, label = "ex6 wald")
})

test_that("rwgen Ex 7: Bayesian bootstrap with priorpowers() and mata variance", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bayes ival1_, reps(100) rseed(20)",
      "generate double prior_l2 = runiform(5, 15)",
      "rwgen bayes ival2_, reps(100) priorpowers(prior_l2)",
      'mata: variance(st_data(1, "ival1_1-ival1_100")\')',
      'mata: variance(st_data(1, "ival2_1-ival2_100")\')',
      "bootstrap, iweights(ival2_1-ival2_100): regress mpg weight foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # Extract the two printed Mata variance values
  var_lines <- grep("^\\s*[0-9]*\\.[0-9]+", res$lines, value = TRUE, perl = TRUE)
  expect_true(length(var_lines) >= 2L, info = res$output)
  if (length(var_lines) >= 2L) {
    v1 <- as.numeric(trimws(var_lines[[1]]))
    v2 <- as.numeric(trimws(var_lines[[2]]))
    # Manual: v1 ~ .0001778708, v2 ~ .000016411 (higher prior powers concentrate Dirichlet weights)
    expect_lt(v1, 1e-3)
    expect_lt(v2, v1)
  }

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0065879), tol = 1e-5, label = "ex7 obs weight")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-1.650029), tol = 1e-4, label = "ex7 obs foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(41.6797), tol = 5e-4, label = "ex7 obs _cons")
})

test_that("rwgen Ex 8: Bayesian bootstrap with id(foreign) uniqueness", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bayes uiv_, reps(1) id(foreign)",
      "by foreign: summarize uiv_1",
      "quietly summarize uiv_1",
      'display "USUM=" r(sum)',
      "quietly summarize uiv_1 if foreign == 0",
      'display "SD0=" r(sd)',
      'display "N0=" r(N)',
      "quietly summarize uiv_1 if foreign == 1",
      'display "SD1=" r(sd)',
      'display "N1=" r(N)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Weights must sum to 1 and be identical within each id(foreign) group (sd == 0)
  expect_equal(manual_num(res, "USUM"), 1, tolerance = 1e-4)
  expect_equal(manual_num(res, "N0"), 52)
  expect_equal(manual_num(res, "N1"), 22)
  expect_equal(manual_num(res, "SD0"), 0, tolerance = 1e-10)
  expect_equal(manual_num(res, "SD1"), 0, tolerance = 1e-10)
})

test_that("rwgen stored results: r() for bsample and bayes (p. 10)", {
  res <- run_manual_example(
    c(
      'use "lowbirth2.dta", clear',
      "rwgen bsample frq_, reps(5) rseed(1) cluster(pairid) idcluster(newpairid)",
      'display "BS_N=" r(N)',
      'display "BS_NREPS=" r(N_reps)',
      'display "BS_NCLUST=" r(N_clust)',
      'display "BS_METHOD=" r(method)',
      'display "BS_STUB=" r(stub)',
      'display "BS_CLUST=" r(cluster)',
      'display "BS_IDCLUST=" r(idcluster)',
      'display "BS_NEW=" r(newvarlist)',
      'use "auto.dta", clear',
      "rwgen bayes uiv_, reps(2) rseed(20) id(foreign)",
      'display "BA_N=" r(N)',
      'display "BA_NREPS=" r(N_reps)',
      'display "BA_METHOD=" r(method)',
      'display "BA_STUB=" r(stub)',
      'display "BA_ID=" r(id)',
      'display "BA_PP=" r(priorpowers)',
      'display "BA_NEW=" r(newvarlist)'
    ),
    data = c("lowbirth2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # rwgen bsample
  expect_equal(manual_num(res, "BS_N"), 112)
  expect_equal(manual_num(res, "BS_NREPS"), 5)
  expect_equal(manual_num(res, "BS_NCLUST"), 56)
  expect_identical(manual_tag(res, "BS_METHOD"), "bsample")
  expect_identical(manual_tag(res, "BS_STUB"), "frq_")
  expect_identical(manual_tag(res, "BS_CLUST"), "pairid")
  expect_identical(manual_tag(res, "BS_IDCLUST"), "newpairid")
  expect_identical(manual_tag(res, "BS_NEW"), "frq_1 frq_2 frq_3 frq_4 frq_5")
  # rwgen bayes
  expect_equal(manual_num(res, "BA_N"), 74)
  expect_equal(manual_num(res, "BA_NREPS"), 2)
  expect_identical(manual_tag(res, "BA_METHOD"), "bayes")
  expect_identical(manual_tag(res, "BA_STUB"), "uiv_")
  expect_identical(manual_tag(res, "BA_ID"), "foreign")
  expect_identical(manual_tag(res, "BA_PP"), "-1")
  expect_identical(manual_tag(res, "BA_NEW"), "uiv_1 uiv_2")
})
