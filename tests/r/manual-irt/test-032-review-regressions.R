# Regression tests for code-review fixes across [IRT] commands.

test_that("IRT review 1: predict reads live dataset after gsort, holdout if, and use", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "gen long id = _n",
      "irt 2pl q1-q9",
      "predict th_orig, latent",
      "gsort -id",
      "predict th_sorted, latent",
      "gen double diff_sort = abs(th_orig - th_sorted)",
      "quietly summarize diff_sort",
      'display "MAX_SORT_DIFF=" %16.12g r(max)',
      'save "holdout.dta", replace',
      "sort id",
      "irt 2pl q1-q9 if id <= 500",
      "predict th_oos, latent",
      "quietly count if id > 500 & !missing(th_oos)",
      'display "OOS_N=" %16.12g r(N)',
      "gen double raw_sum = q1 + q2 + q3 + q4 + q5 + q6 + q7 + q8 + q9",
      "correlate th_oos raw_sum if id > 500",
      'display "OOS_CORR=" %16.12g r(rho)',
      'use "holdout.dta", clear',
      "keep if id > 600",
      "predict th_new, latent",
      "quietly count if !missing(th_new)",
      'display "NEW_N=" %16.12g r(N)',
      'display "NEW_MATCH_N=" %16.12g _N'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "MAX_SORT_DIFF", 0.0, tol = 1e-10)
  expect_manual_num_approx(res, "OOS_N", 300, tol = 0)
  expect_true(manual_num(res, "OOS_CORR") > 0.90)
  expect_manual_num_approx(res, "NEW_N", 200, tol = 0)
  expect_manual_num_approx(res, "NEW_MATCH_N", 200, tol = 0)
})

test_that("IRT review 2: estmetric handles arbitrary group() names and multi-group GRM cutpoints", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "clonevar school = female",
      "irt 2pl q1-q5, group(school)",
      'display "S1_BEGIN"',
      "irt, estmetric",
      'display "S2_BEGIN"',
      'use "charity.dta", clear',
      "gen byte grp = mod(_n, 2)",
      "irt grm ta1-ta5, group(grp)",
      "irt, estmetric"
    ),
    data = c("masc2", "charity")
  )

  expect_identical(res$status, 0L, info = res$output)
  s1 <- manual_section(res, "S1_BEGIN", "S2_BEGIN")
  expect_false(any(grepl("^\\s*1\\.school\\s+", s1$lines)))
  expect_true(sum(grepl("^\\s*_cons\\s+", s1$lines)) >= 10L)

  s2 <- manual_section(res, "S2_BEGIN")
  expect_manual_output_match(s2, "ta1:cut1")
  expect_manual_output_match(s2, "ta1:cut2")
  expect_manual_output_match(s2, "ta1:cut3")
})

test_that("IRT review 3: fweight validation/replication, pweight default robust, and per-slot scores", {
  res_bad_fw <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "gen double badw = 1.5",
      "irt 1pl q1-q5 [fw=badw]"
    ),
    data = "masc1"
  )
  expect_true(res_bad_fw$status != 0L)
  expect_true(grepl("noninteger", res_bad_fw$output, ignore.case = TRUE))

  res_pw_oim <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "gen double pw = 1 + mod(_n, 2)",
      "irt 1pl q1-q5 [pw=pw], vce(oim)"
    ),
    data = "masc1"
  )
  expect_true(res_pw_oim$status != 0L)

  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "keep in 1/200",
      "gen int fw = 1 + mod(_n, 3)",
      "irt 2pl q1-q5 [fw=fw], vce(robust)",
      'display "FW_N=" %16.12g e(N)',
      'display "FW_LL=" %16.12g e(ll)',
      "matrix FW_B = e(b)",
      "matrix FW_V = e(V)",
      "matrix FW_NMAT = e(_N)",
      'display "FW_N1=" %16.12g FW_NMAT[1,1]',
      'display "FW_A1=" %16.12g FW_B[1,1]',
      'display "FW_VA1=" %16.12g FW_V[1,1]',
      "expand fw",
      "irt 2pl q1-q5, vce(robust)",
      'display "EX_N=" %16.12g e(N)',
      'display "EX_LL=" %16.12g e(ll)',
      "matrix EX_B = e(b)",
      "matrix EX_V = e(V)",
      'display "EX_A1=" %16.12g EX_B[1,1]',
      'display "EX_VA1=" %16.12g EX_V[1,1]',
      'use "masc1.dta", clear',
      "keep in 1/200",
      "gen double pw = 1 + mod(_n, 2)",
      "irt 1pl q1-q5 [pw=pw]",
      'display "PW_VCE=" e(vce)',
      'display "PW_VCETYPE=" e(vcetype)',
      "gen int fw1 = 1 + mod(_n, 3)",
      "irt 1pl q1-q5 [fw=fw1]",
      "predict sc*, scores",
      'display "SC_DIFF=" %16.12g abs(sc1[1] - sc3[1])',
      "gen double sum_sc_a = fw1 * (sc1 + sc3 + sc5 + sc7 + sc9)",
      "quietly summarize sum_sc_a",
      'display "SC_SUM=" %16.12g r(sum)',
      "gen double bigw = 1000",
      "irt 2pl q1-q5 [fw=bigw]",
      'display "BIG_CONV=" %16.12g e(converged)',
      'display "BIG_LL=" %16.12g e(ll)',
      "irt 2pl q1-q5",
      'display "UNW_LL=" %16.12g e(ll)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "FW_N", manual_num(res, "EX_N"), tol = 0)
  expect_manual_num_approx(res, "FW_N1", manual_num(res, "EX_N"), tol = 0)
  expect_manual_num_approx(res, "FW_LL", manual_num(res, "EX_LL"), tol = 1e-4)
  expect_manual_num_approx(res, "FW_A1", manual_num(res, "EX_A1"), tol = 1e-4)
  expect_manual_num_approx(res, "FW_VA1", manual_num(res, "EX_VA1"), tol = 1e-4)
  expect_equal(manual_tag(res, "PW_VCE"), "robust")
  expect_equal(manual_tag(res, "PW_VCETYPE"), "Robust")
  expect_true(manual_num(res, "SC_DIFF") > 1e-4)
  expect_manual_num_approx(res, "SC_SUM", 0.0, tol = 0.05)
  expect_manual_num_approx(res, "BIG_CONV", 1, tol = 0)
  expect_manual_num_approx(res, "BIG_LL", 1000 * manual_num(res, "UNW_LL"), tol = 1.0)
})

test_that("IRT review 4: estat greport polytomous byparm/varlist/seqlabel/fmt and post cleanup", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "gen byte grp = mod(_n, 2)",
      "irt grm ta1-ta5, group(grp)",
      'display "G_BEGIN"',
      "estat greport ta1 ta3, byparm seqlabel sort(b) se(%8.3f) t(%7.2f) p(%6.4f)",
      "matrix GR_B = r(b)",
      'display "GR_COLS=" %16.12g colsof(GR_B)',
      'display "G_END"'
    ),
    data = "charity"
  )

  expect_identical(res$status, 0L, info = res$output)
  g <- manual_section(res, "G_BEGIN", "G_END")
  expect_manual_output_match(g, "ta1:1")
  expect_manual_output_match(g, "ta1:2")
  expect_manual_output_match(g, "ta1:3")
  expect_manual_output_match(g, "ta3:1")
  expect_false(any(grepl("\\bta2\\b", g$lines)))
  # 2 items * (1 discrim + 3 diffs) * 2 groups + 2 groups * (mean, var) = 20
  expect_manual_num_approx(g, "GR_COLS", 20, tol = 0)

  res_post <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      "estat report q3 q5 q8, sort(a, descending) byparm alabel(Slope) post",
      "test _b[q5:Slope] = _b[q3:Slope]",
      "estat vce"
    ),
    data = "masc1"
  )
  expect_identical(res_post$status, 0L, info = res_post$output)

  res_after_post_replay <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      "estat report q3 q5 q8, post",
      "irt"
    ),
    data = "masc1"
  )
  expect_true(res_after_post_replay$status != 0L)

  res_after_post_pred <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      "estat report q3 q5 q8, post",
      "predict th_bad, latent"
    ),
    data = "masc1"
  )
  expect_true(res_after_post_pred$status != 0L)
})

test_that("IRT review 5: diflogistic and difmh validate fweight, binary group, and binary items", {
  for (cmd in c("diflogistic", "difmh")) {
    r_pw <- run_manual_example(c(
      'use "masc2.dta", clear',
      "gen double w = 1",
      sprintf("%s q1-q5 [pw=w], group(female)", cmd)
    ), data = "masc2")
    expect_true(r_pw$status != 0L, info = paste(cmd, "pw"))

    r_iw <- run_manual_example(c(
      'use "masc2.dta", clear',
      "gen double w = 1",
      sprintf("%s q1-q5 [iw=w], group(female)", cmd)
    ), data = "masc2")
    expect_true(r_iw$status != 0L, info = paste(cmd, "iw"))

    r_badfw <- run_manual_example(c(
      'use "masc2.dta", clear',
      "gen double w = 1.5",
      sprintf("%s q1-q5 [fw=w], group(female)", cmd)
    ), data = "masc2")
    expect_true(r_badfw$status != 0L, info = paste(cmd, "badfw"))

    r_grp <- run_manual_example(c(
      'use "masc2.dta", clear',
      "gen byte g12 = female + 1",
      sprintf("%s q1-q5, group(g12)", cmd)
    ), data = "masc2")
    expect_true(r_grp$status != 0L, info = paste(cmd, "group 1/2"))

    r_item <- run_manual_example(c(
      'use "charity.dta", clear',
      "gen byte g = mod(_n, 2)",
      sprintf("%s ta1-ta3, group(g)", cmd)
    ), data = "charity")
    expect_true(r_item$status != 0L, info = paste(cmd, "non-binary items"))
  }
})

test_that("IRT review 6-10: bracket weights, a(step)b numlist, from() copy/skip, ambiguous predict", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "gen int w = 1",
      "gen byte tag = 1",
      "irt 1pl q1-q5 [fw=w] if tag[1] == 1",
      'display "BRACKET_N=" %16.12g e(N)',
      "irt 2pl q1-q5",
      'irtgraph tcc, thetalines(-2(1)2) xlabel(-4(2)4)',
      'graph export "tcc_step.svg", replace',
      'display "TCC_X=" r(xvals)',
      "irt 2pl q1-q4",
      "matrix b_sub = e(b)",
      'display "SUB_Q1A=" %16.12g b_sub[1,1]',
      'display "SUB_Q1B=" %16.12g b_sub[1,2]',
      "irt 2pl q1-q5, from(b_sub) noestimate",
      "matrix b_big = e(b)",
      'display "BIG_Q1A=" %16.12g b_big[1,1]',
      'display "BIG_Q5B=" %16.12g b_big[1,10]',
      "irt 2pl q1-q4, from(b_sub, copy) noestimate",
      "matrix b_cp = e(b)",
      'display "CP_Q1A=" %16.12g b_cp[1,1]',
      "irt 2pl q1-q5, from(b_sub, skip) noestimate",
      'display "SKIP_OK=1"',
      "irt 2pl q1-q5",
      "predict p_all*",
      "predict p_q1, outcome(q1)",
      'use "charity.dta", clear',
      "irt grm ta1-ta5",
      "predict xb_ta1, xb outcome(ta1)",
      'display "GRM_XB_OK=1"'
    ),
    data = c("masc1", "charity")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "BRACKET_N", 800, tol = 0)
  expect_equal(manual_num_vec(res, "TCC_X"), c(-2, -1, 0, 1, 2), tolerance = 1e-6)
  svg_tcc <- paste(readLines(file.path(res$workdir, "tcc_step.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl(">-4<", svg_tcc) && grepl(">-2<", svg_tcc) && grepl(">2<", svg_tcc) && grepl(">4<", svg_tcc))
  expect_manual_num_approx(res, "BIG_Q1A", manual_num(res, "SUB_Q1A"), tol = 1e-8)
  # b_sub[1,10] is var(Theta)=1.0 in the 4-item submodel; named matching must NOT copy it into q5:_cons
  expect_true(abs(manual_num(res, "BIG_Q5B") - 1.0) > 1e-4)
  expect_manual_num_approx(res, "CP_Q1A", manual_num(res, "SUB_Q1A"), tol = 1e-8)
  expect_manual_num_approx(res, "SKIP_OK", 1, tol = 0)
  expect_manual_num_approx(res, "GRM_XB_OK", 1, tol = 0)

  r_amb_p <- run_manual_example(c(
    'use "masc1.dta", clear',
    "irt 2pl q1-q5",
    "predict p"
  ), data = "masc1")
  expect_true(r_amb_p$status != 0L)

  r_amb_xb <- run_manual_example(c(
    'use "masc1.dta", clear',
    "irt 2pl q1-q5",
    "predict x, xb"
  ), data = "masc1")
  expect_true(r_amb_xb$status != 0L)
})

test_that("IRT review 11-12: unique multi-group iif columns, graph combine viewBox, and tif+se legend", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "irt 2pl q1-q3, group(female)",
      'irtgraph iif q1 q2, data("mg_iif.dta", replace)',
      'irtgraph tif, se name(tif_mg, replace)',
      'graph export "tif_mg.svg", replace',
      "scatter q1 q2, name(sc1, replace)",
      'graph combine sc1 tif_mg, xsize(8) ysize(5) name(comb1, replace)',
      'graph combine comb1 tif_mg, xsize(10) ysize(5)',
      'graph export "comb_nested.svg", replace'
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  d_iif <- haven::read_dta(file.path(res$workdir, "mg_iif.dta"))
  expect_false(anyDuplicated(names(d_iif)) > 0)
  expect_equal(ncol(d_iif), 5L)

  svg_tif <- paste(readLines(file.path(res$workdir, "tif_mg.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("Test information, Male", svg_tif))
  expect_true(grepl("Test information, Female", svg_tif))
  expect_true(grepl("Standard error, Male", svg_tif))
  expect_true(grepl("Standard error, Female", svg_tif))

  svg_comb <- paste(readLines(file.path(res$workdir, "comb_nested.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl('viewBox="0 0 800 500"', svg_comb))
  expect_true(grepl('preserveAspectRatio="xMidYMid meet"', svg_comb))
})

test_that("IRT review pass 2 - lifecycle: active_irt gates stale models after regress, restore, and bootstrap", {
  for (cmd in c("irt", "irtgraph icc", "estat report", "estat greport")) {
    r <- run_manual_example(
      c(
        'use "masc1.dta", clear',
        "irt 2pl q1-q5",
        "regress q1 q2 q3",
        cmd
      ),
      data = "masc1"
    )
    expect_true(r$status != 0L, info = paste("expected failure after regress for:", cmd, "\n", r$output))
  }

  r_restore <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q5",
      "regress q1 q2 q3",
      "estimates store m_reg",
      "estimates restore m_reg",
      "irt"
    ),
    data = "masc1"
  )
  expect_true(r_restore$status != 0L, info = r_restore$output)

  r_bs <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "keep in 1/200",
      "bootstrap _b, reps(5) seed(123): irt 1pl q1-q5",
      'display "BS_VCE=" e(vce)',
      "capture noisily irt",
      'display "RC_REPLAY=" _rc',
      "capture noisily irtgraph icc",
      'display "RC_GRAPH=" _rc'
    ),
    data = "masc1"
  )
  expect_identical(r_bs$status, 0L, info = r_bs$output)
  expect_equal(manual_tag(r_bs, "BS_VCE"), "bootstrap")
  expect_true(manual_num(r_bs, "RC_REPLAY") != 0)
  expect_true(manual_num(r_bs, "RC_GRAPH") != 0)
})

test_that("IRT review pass 2 - cns(), gsepguessing, and multi-group post unique column names", {
  bad_cns <- list(
    c('use "masc1.dta", clear', "irt (2pl q1, cns(b@k1)) (2pl q2, cns(b@k1)) (2pl q3-q5)"),
    c('use "charity.dta", clear', "irt (gpcm ta1, cns(a@1 b2@0.5)) (gpcm ta2-ta5)"),
    c('use "masc1.dta", clear', "irt (2pl q1, cns(a2@1)) (2pl q2-q5)"),
    c('use "charity.dta", clear', "irt (grm ta1, cns(a@1 b9@2)) (grm ta2-ta5)"),
    c('use "masc1.dta", clear', "irt (2pl q1, cns(c@0.2)) (2pl q2-q5)"),
    c('use "masc1.dta", clear', "irt (3pl q1, cns(c@-0.1)) (3pl q2-q5)"),
    c('use "masc1.dta", clear', "irt (3pl q1, cns(c@1.2)) (3pl q2-q5)"),
    c('use "masc1.dta", clear', "irt 3pl q1-q5, gsepguessing")
  )
  for (code in bad_cns) {
    r <- run_manual_example(code, data = c("masc1", "charity"))
    expect_true(r$status != 0L, info = paste("expected cns/gsepguessing error for:", paste(code, collapse = " ; ")))
  }

  r_ok <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "irt (gpcm ta1, cns(a@1 b1@-1)) (gpcm ta2-ta5)",
      'display "GPCM_PREFIX_OK=1"',
      'use "masc2.dta", clear',
      "irt 3pl q1-q5, group(female) gsepguessing",
      "matrix B3 = e(b)",
      'display "C0_COL=" %16.12g colnumb(B3, "/:c#0bn.female")',
      'display "C1_COL=" %16.12g colnumb(B3, "/:c#1.female")',
      'display "G3_BEGIN"',
      "irt",
      'display "G3_END"',
      'irtgraph icc q1, saving("gsep_q1.svg", replace)',
      "irt (0: 2pl q4) (1: 2pl q4) (2pl q1 q2 q3 q5), group(female)",
      "estat report, post",
      "matrix BP = e(b)",
      'display "BP_UNIQUE_Q4_0=" %16.12g colnumb(BP, "0.q4:Diff")',
      'display "BP_UNIQUE_Q4_1=" %16.12g colnumb(BP, "1.q4:Diff")',
      'display "BP_MEAN1=" %16.12g colnumb(BP, "mean(Theta)#1")',
      "test _b[0.q4:Diff] = _b[1.q4:Diff]",
      'display "T_CHI2=" %16.12g r(chi2)',
      "irt (0: 2pl q4) (1: 2pl q4) (2pl q1 q2 q3 q5), group(female)",
      "estat greport, post",
      "matrix BG = e(b)",
      'display "BG_UNIQUE_Q4_0=" %16.12g colnumb(BG, "0.q4:Diff")',
      'display "BG_UNIQUE_Q4_1=" %16.12g colnumb(BG, "1.q4:Diff")',
      "test _b[0.q4:Diff] = _b[1.q4:Diff]",
      'display "TG_CHI2=" %16.12g r(chi2)'
    ),
    data = c("charity", "masc2")
  )
  expect_identical(r_ok$status, 0L, info = r_ok$output)
  expect_manual_num_approx(r_ok, "GPCM_PREFIX_OK", 1, tol = 0)
  expect_true(manual_num(r_ok, "C0_COL") > 0)
  expect_true(manual_num(r_ok, "C1_COL") > 0)
  expect_true(manual_num(r_ok, "C0_COL") != manual_num(r_ok, "C1_COL"))
  g3 <- manual_section(r_ok, "G3_BEGIN", "G3_END")
  # One trailing Guess line per group (2 total across 2 groups, not 10)
  expect_equal(sum(grepl("^\\s*Guess\\s+", g3$lines)), 2L)
  expect_true(manual_num(r_ok, "BP_UNIQUE_Q4_0") > 0)
  expect_true(manual_num(r_ok, "BP_UNIQUE_Q4_1") > 0)
  expect_true(manual_num(r_ok, "BP_MEAN1") > 0)
  expect_true(manual_num(r_ok, "T_CHI2") > 0)
  expect_true(manual_num(r_ok, "BG_UNIQUE_Q4_0") > 0)
  expect_true(manual_num(r_ok, "BG_UNIQUE_Q4_1") > 0)
  expect_manual_num_approx(r_ok, "TG_CHI2", manual_num(r_ok, "T_CHI2"), tol = 1e-6)
})

test_that("IRT review pass 2 - XML prolog SVG, name() replace check, and validation parity", {
  ext_svg <- tempfile(fileext = ".svg")
  on.exit(unlink(ext_svg), add = TRUE)
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<!-- external header comment -->',
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 500 300"><rect width="500" height="300" fill="#eef"/></svg>'
  ), ext_svg)

  r <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q5",
      'irtgraph icc q1, name(g_dup, replace)',
      sprintf('graph combine "%s" g_dup, xsize(8) ysize(4)', ext_svg),
      'graph export "ext_comb.svg", replace',
      'display "R_BEGIN"',
      "estat report q1-q3",
      'display "R_END"'
    ),
    data = "masc1"
  )
  expect_identical(r$status, 0L, info = r$output)
  svg_ext <- paste(readLines(file.path(r$workdir, "ext_comb.svg"), warn = FALSE), collapse = "\n")
  expect_false(grepl("<\\?xml", svg_ext))
  expect_false(grepl("external header comment", svg_ext))
  expect_true(grepl('viewBox="0 0 500 300"', svg_ext))
  sec_r <- manual_section(r, "R_BEGIN", "R_END")
  expect_manual_output_match(sec_r, "^\\s*q1\\s*$")
  expect_manual_output_match(sec_r, "^\\s*q3\\s*$")
  expect_false(any(grepl("^\\s*q4\\s*$", sec_r$lines)))

  bad_cmds <- list(
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "irtgraph icc q1, name(g_dup)", "irtgraph icc q2, name(g_dup)"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "irtgraph icc q1, name(g1)", "irtgraph icc q2, name(g2)", "graph combine g1 g2, name(g1)"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "estat report nonexistent"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5, from(no_such_mat)"),
    c('use "masc2.dta", clear', "diflogistic q1-q5, group(female) items(q9)"),
    c('use "masc2.dta", clear', "difmh q1-q5, group(female) items(q9)"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "estat report, bogusopt"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "estat greport, bogusopt"),
    c('use "masc1.dta", clear', "irt 2pl q1-q5", "predict th, latent bogusopt"),
    c('use "masc2.dta", clear', "diflogistic q1-q5, group(female) bogusopt"),
    c('use "masc2.dta", clear', "difmh q1-q5, group(female) bogusopt")
  )
  for (code in bad_cmds) {
    rb <- run_manual_example(code, data = c("masc1", "masc2"))
    expect_true(rb$status != 0L, info = paste("expected validation error for:", paste(code, collapse = " ; ")))
  }
})

test_that("IRT review pass 2 - svy: irt subpop/df_r, cluster, mcaghermite, ghermite, and dnumerical", {
  r <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "gen byte stratum = 1 + (_n > 400)",
      "gen int psu = 1 + mod(_n - 1, 5) + 5 * (stratum - 1)",
      "gen double pw = 1 + mod(_n, 2)",
      "gen byte sub = (psu != 1)",
      "svyset psu [pw=pw], strata(stratum)",
      'display "SVY_BEGIN"',
      "svy, subpop(sub): irt 1pl q1-q5",
      'display "SVY_END"',
      'display "SVY_STRATA=" %16.12g e(N_strata)',
      'display "SVY_PSU=" %16.12g e(N_psu)',
      'display "SVY_DFR=" %16.12g e(df_r)',
      'display "SVY_PREFIX=" e(prefix)',
      "matrix RT = r(table)",
      'display "RT_DF=" %16.12g RT[7,1]',
      'display "RT_CRIT=" %16.12g RT[8,1]',
      "irt 2pl q1-q5",
      "matrix V_OIM = e(V)",
      'display "LL_MVAG=" %16.12g e(ll)',
      'display "SE_OIM=" %16.12g sqrt(V_OIM[1,1])',
      "irt 2pl q1-q5, vce(cluster psu)",
      "matrix V_CL = e(V)",
      'display "CL_VCE=" e(vce)',
      'display "CL_N=" %16.12g e(N_clust)',
      'display "SE_CL=" %16.12g sqrt(V_CL[1,1])',
      "irt 2pl q1-q5, intmethod(mcaghermite)",
      'display "MCAG_CONV=" %16.12g e(converged)',
      'display "LL_MCAG=" %16.12g e(ll)',
      "irt 2pl q1-q5, intmethod(ghermite) intpoints(15)",
      'display "GH_CONV=" %16.12g e(converged)',
      'display "LL_GH=" %16.12g e(ll)',
      "irt 2pl q1-q5, dnumerical",
      'display "DNUM_CONV=" %16.12g e(converged)',
      'display "LL_DNUM=" %16.12g e(ll)'
    ),
    data = "masc1"
  )
  expect_identical(r$status, 0L, info = r$output)
  sec_svy <- manual_section(r, "SVY_BEGIN", "SVY_END")
  expect_manual_output_match(sec_svy, "P>\\|t\\|")
  expect_manual_output_match(sec_svy, "Design df\\s*=\\s*8")
  expect_manual_num_approx(r, "SVY_STRATA", 2, tol = 0)
  expect_manual_num_approx(r, "SVY_PSU", 10, tol = 0)
  expect_manual_num_approx(r, "SVY_DFR", 8, tol = 0)
  expect_equal(manual_tag(r, "SVY_PREFIX"), "svy")
  expect_manual_num_approx(r, "RT_DF", 8, tol = 0)
  expect_manual_num_approx(r, "RT_CRIT", qt(0.975, 8), tol = 1e-6)

  expect_equal(manual_tag(r, "CL_VCE"), "cluster")
  expect_manual_num_approx(r, "CL_N", 10, tol = 0)
  expect_true(abs(manual_num(r, "SE_CL") - manual_num(r, "SE_OIM")) > 1e-4)

  expect_manual_num_approx(r, "MCAG_CONV", 1, tol = 0)
  expect_manual_num_approx(r, "LL_MCAG", manual_num(r, "LL_MVAG"), tol = 0.05)
  expect_manual_num_approx(r, "GH_CONV", 1, tol = 0)
  expect_manual_num_approx(r, "LL_GH", manual_num(r, "LL_MVAG"), tol = 0.05)
  expect_manual_num_approx(r, "DNUM_CONV", 1, tol = 0)
  expect_manual_num_approx(r, "LL_DNUM", manual_num(r, "LL_MVAG"), tol = 0.01)
})
