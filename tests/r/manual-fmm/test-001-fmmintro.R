# Stata 19 Finite Mixture Models Reference Manual — fmm intro
# https://www.stata.com/manuals/fmmfmmintro.pdf
#
# Mixture of three normal distributions on stamp.dta (485 measurements),
# estat lcprob, marginal predicted density + histogram addplot, posterior
# class probabilities, and 3-class lognormal mixture.

test_that("FMM manual 001 fmm intro: stamp.dta 3-class normal mixture matches manual", {
  res <- run_manual_example(
    c(
      'use "stamp.dta", clear',
      "histogram thickness, bins(80)",
      'graph export "hist_raw.svg", replace',
      "fmm 3: regress thickness",
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "LC_BEGIN"',
      "estat lcprob",
      'display "LC_END"',
      "predict den, density marginal",
      "histogram thickness, bins(80) addplot(line den thickness) legend(pos(6))",
      'graph export "hist_den.svg", replace',
      "predict pr*, classposteriorpr",
      "format %4.3f pr*",
      'display "LIST_BEGIN"',
      "list thickness pr* in 1, abbreviate(10)",
      'display "LIST_END"',
      'display "LN_BEGIN"',
      "fmm 3: glm thickness, family(lognormal)",
      "predict lpr*, classposteriorpr",
      "format %4.3f lpr*",
      'display "LN_LIST_BEGIN"',
      "list thickness lpr* in 1/485, noobs",
      'display "LN_LIST_END"'
    ),
    data = "stamp"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "gsem")
  expect_identical(manual_tag(res, "E_CMD2"), "fmm")
  expect_equal(manual_num(res, "E_N"), 485)
  expect_manual_num_approx(res, "E_LL", 1518.8484, tol = 1e-3)

  expect_manual_output_match(res, "Finite mixture model\\s+Number of obs\\s*=\\s*485")
  expect_manual_row_approx(res, "^\\s*Log likelihood\\s*=", 1518.8484, tol = 1e-3)
  expect_manual_output_match(res, "1\\.Class\\s+\\(base outcome\\)")

  # Class logit intercepts (perm-checked order: Stata gives 1=thin, 2=med, 3=thick)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.6410696, 0.1625089, 3.94, 0.000, 0.3225581, 0.9595812), tol = c(1e-3, 1e-3, 0.015, 1e-3, 1e-3, 1e-3), label = "2.Class _cons")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.8101538, 0.1493673, 5.42, 0.000, 0.5173992, 1.102908), tol = c(1e-3, 1e-3, 0.015, 1e-3, 1e-3, 1e-3), label = "3.Class _cons")

  # Component means and variances
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0712183, 0.0002011, 354.20, 0.000, 0.0708242, 0.0716124), tol = c(5e-4, 5e-4, 0.5, 5e-4, 5e-4, 5e-4), label = "Class 1 mean")
  expect_manual_row_approx(res, "^\\s*var\\(e\\.thic~s\\)\\s+", c(1.71e-6, 4.49e-7, 1.02e-6, 2.86e-6), tol = 1e-6, rel_tol = 0.05, label = "Class 1 var")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0786016, 0.0002496, 314.86, 0.000, 0.0781123, 0.0790909), tol = c(5e-4, 5e-4, 0.5, 5e-4, 5e-4, 5e-4), label = "Class 2 mean")
  expect_manual_row_approx(res, "^\\s*var\\(e\\.thic~s\\)\\s+", c(5.74e-6, 9.98e-7, 4.08e-6, 8.07e-6), tol = 2e-6, rel_tol = 0.05, label = "Class 2 var")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0988789, 0.0012583, 78.58, 0.000, 0.0964127, 0.1013451), tol = 5e-4, label = "Class 3 mean")
  expect_manual_row_approx(res, "^\\s*var\\(e\\.thic~s\\)\\s+", c(0.0001967, 0.0000223, 0.0001575, 0.0002456), tol = 5e-5, rel_tol = 0.05, label = "Class 3 var")

  # estat lcprob with logit-transformed CIs
  lc <- manual_section(res, "LC_BEGIN", "LC_END")
  expect_manual_output_match(lc, "Latent class marginal probabilities\\s+Number of obs\\s*=\\s*485")
  expect_manual_row_approx(lc, "^\\s*1\\s+", c(0.1942968, 0.0221242, 0.1545535, 0.2413428), tol = 1e-3, label = "lcprob 1")
  expect_manual_row_approx(lc, "^\\s*2\\s+", c(0.3688746, 0.0286318, 0.3147305, 0.4265356), tol = 1e-3, label = "lcprob 2")
  expect_manual_row_approx(lc, "^\\s*3\\s+", c(0.4368286, 0.027885, 0.383149, 0.49203), tol = 1e-3, label = "lcprob 3")

  # Plots exported and distinct
  expect_manual_plot_saved(res, "hist_raw.svg")
  expect_manual_plot_saved(res, "hist_den.svg")
  expect_manual_plots_distinct(res, c("hist_raw.svg", "hist_den.svg"))

  # Observation 1 posterior probability (thickness = .06 -> class 3 = 1.000)
  lst <- manual_section(res, "LIST_BEGIN", "LIST_END")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+", c(0.06, 0.000, 0.000, 1.000), tol = 0.002, label = "obs 1 normal posterior")

  # Lognormal 3-class mixture posterior probabilities from manual table (page 9)
  ln_lst <- manual_section(res, "LN_LIST_BEGIN", "LN_LIST_END")
  ln_checks <- list(
    list(t = 0.060, p = c(0.889, 0.000, 0.111)),
    list(t = 0.071, p = c(0.996, 0.000, 0.004)),
    list(t = 0.077, p = c(0.532, 0.437, 0.031)),
    list(t = 0.080, p = c(0.056, 0.915, 0.028)),
    list(t = 0.086, p = c(0.006, 0.006, 0.988))
  )
  for (chk in ln_checks) {
    pat <- sprintf("^\\s*%s\\s+", sub("^0", "", sprintf("%.3f", chk$t)))
    pat_alt <- sprintf("^\\s*(?:0?\\.%s)\\s+", sub("^0\\.", "", sprintf("%.3f", chk$t)))
    # Strip trailing zeros in Stata %g display for .06, .08, etc.
    gstr <- sub("^0\\.", "\\.", sub("0+$", "", sprintf("%.3f", chk$t)))
    pat_g <- sprintf("^\\s*(?:%s|0?%s)\\s+", gsub("\\.", "\\\\.", gstr), gsub("\\.", "\\\\.", gstr))
    hits <- grep(pat_g, ln_lst$lines, value = TRUE, perl = TRUE)
    expect_true(length(hits) > 0L, info = paste("Missing thickness", chk$t, "in lognormal list:\n", paste(head(ln_lst$lines, 30), collapse = "\n")))
    if (length(hits) > 0L) {
      expect_manual_row_approx(
        list(lines = hits[1], output = hits[1]),
        pat_g, chk$p, tol = 0.02,
        label = paste("lognormal posterior at", chk$t)
      )
    }
  }
})
