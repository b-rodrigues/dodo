# Stata 19 Item Response Theory Reference Manual — irt constraints
# https://www.stata.com/manuals/irtirtconstraints.pdf
#
# Example 1: Fixed-value constraints in a 2PL model (masc1.dta)
# Example 2: Constraining slopes/intercepts (beta@k1) in a group 2PL model (masc2.dta)
# Plus constraint tests across 1PL, 3PL, GRM, NRM, PCM/GPCM, and RSM.

test_that("IRT manual 021 irt constraints: example 1 fixed-value 2PL constraints", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt (2pl q1) (2pl q2 q3 q4)",
      "irt (2pl q1, cns(a@1.5 b@-.5)) (2pl q2 q3 q4)",
      'display "E_LL=" %16.12g e(ll)',
      'display "E_N=" %16.12g e(N)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "E_N", 800, tol = 0)
  expect_manual_num_approx(res, "E_LL", -1995.0643, tol = 2e-3)
  expect_manual_output_match(res, "Discrim\\s+1\\.5\\s+\\(constrained\\)")
  expect_manual_output_match(res, "Diff\\s+-\\.5\\s+\\(constrained\\)")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.70149, 0.1469275, 4.77, 0.000), tol = 3e-3, label = "q2:a")
  expect_manual_row_approx(res, "^\\s*Diff\\s+", c(-0.1455087, 0.1131457, -1.29, 0.198), tol = 3e-3, label = "q2:b")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.9136072, 0.1960573, 4.66, 0.000), tol = 4e-3, label = "q3:a")
  expect_manual_row_approx(res, "^\\s*Diff\\s+", c(-1.726684, 0.2977765, -5.80, 0.000), tol = 6e-3, label = "q3:b")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.742854, 0.1556356, 4.77, 0.000), tol = 3e-3, label = "q4:a")
  expect_manual_row_approx(res, "^\\s*Diff\\s+", c(0.3541431, 0.1220373, 2.90, 0.004), tol = 3e-3, label = "q4:b")
})

test_that("IRT manual 021 irt constraints: example 2 beta@k1 in group 2PL", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "irt (0: 2pl q1) (1: 2pl q1) (2pl q2 q3 q4), group(female)",
      'display "EX2_BEGIN"',
      "irt (0: 2pl q1, cns(beta@k1)) (1: 2pl q1, cns(beta@k1)) (2pl q2 q3 q4), group(female)",
      'display "E_LL=" %16.12g e(ll)',
      'display "ESTMETRIC_BEGIN"',
      "irt, estmetric"
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  ex2 <- manual_section(res, "EX2_BEGIN", "ESTMETRIC_BEGIN")
  expect_manual_num_approx(ex2, "E_LL", -3778.3646, tol = 3e-3)
  expect_manual_row_approx(ex2, "^\\s*Discrim\\s+", c(1.756291, 0.6093519, 2.88, 0.004), tol = 1e-2, label = "m:q1:a")
  expect_manual_row_approx(ex2, "^\\s*Diff\\s+", c(-0.3976132, 0.0983202, -4.04, 0.000), tol = 5e-3, label = "m:q1:b")
  expect_manual_row_approx(ex2, "^\\s*Discrim\\s+", c(1.000017, 0.2965882, 3.37, 0.001), tol = 1e-2, label = "f:q1:a")
  expect_manual_row_approx(ex2, "^\\s*Diff\\s+", c(-0.6983125, 0.2424141, -2.88, 0.004), tol = 8e-3, label = "f:q1:b")
  expect_manual_row_approx(ex2, "^\\s*mean\\(Theta\\)\\s+", c(-0.0903098, 0.1215655), tol = 5e-3, label = "f:mean")
  expect_manual_row_approx(ex2, "^\\s*var\\(Theta\\)\\s+", c(1.295406, 0.4927367), tol = 2e-2, label = "f:var")

  em <- manual_section(res, "ESTMETRIC_BEGIN")
  expect_manual_output_match(em, "\\[q1\\]0bn\\.female\\s*-\\s*\\[q1\\]1\\.female\\s*=\\s*0")
  expect_manual_output_match(em, "\\[/\\]mean\\(Theta\\)#0bn\\.female\\s*=\\s*0")
  expect_manual_output_match(em, "\\[/\\]var\\(Theta\\)#0bn\\.female\\s*=\\s*1")
  # Both Male and Female q1 _cons equal .6983246
  cons_hits <- grep("^\\s*_cons\\s+.*\\.698", em$lines, perl = TRUE)
  expect_true(length(cons_hits) >= 2L, info = paste("Expected two equal q1 _cons=.698 rows\n", em$output))
})

test_that("IRT manual 021 irt constraints: 1PL, 3PL, GRM, NRM, PCM, RSM constraints", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 1pl q1-q9, cns(a@0.8)",
      "irt 2pl q1-q9, cns(a@k1)",
      'display "LL_2PL_EQ=" %16.12g e(ll)',
      "irt 3pl q1-q9, cns(c@0.1)",
      "irt (3pl q1, cns(c@k1)) (3pl q2, cns(c@k1)) (3pl q3-q9)",
      'use "charity.dta", clear',
      "irt grm ta1-ta5, cns(a@0.8)",
      "irt (grm ta1, cns(a@0.8 b1@-2 b2@0 b3@2)) (grm ta2-ta5)",
      "irt pcm ta1-ta5, cns(a@0.8)",
      "irt (gpcm ta1 ta2, cns(a@k1)) (gpcm ta3-ta5)",
      "irt rsm ta1-ta5, cns(a@0.8)",
      'use "science.dta", clear',
      "irt (nrm q1, cns(a1@1 a2@1.1)) (nrm q2-q4)"
    ),
    data = c("masc1", "charity", "science")
  )

  expect_identical(res$status, 0L, info = res$output)
  # 2PL with all a constrained equal equals 1PL!
  expect_manual_num_approx(res, "LL_2PL_EQ", -4142.3516, tol = 2e-3)
})
