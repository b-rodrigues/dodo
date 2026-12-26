# Stata 19 Base Reference Manual — rocregplot
# https://www.stata.com/manuals/rrocregplot.pdf
#
# Examples covered (21/21 manual commands):
#   Example 1: Parametric ROC on nnhs (at1/at2/at3)
#   Example 2: Maximum likelihood ROC on dp (roc .7, roc .2, invroc .5) + Technical note testnl
#   Example 3: Parametric bootstrap ROC, invROC, and ROC value on dp + pnorm
#   Example 4: Nonparametric ROC on hanley (noboot, exact AUC = .8407708)
#   Example 5: Maximum likelihood marginal ROC on ct2 (classvars(mod1 mod3), roc/invroc)
#
# Known Dodo gaps documented by honest failing assertions below:
#   - Ex 1: rocregplot renders 1 empirical curve with roctab labels ("1 - Specificity" /
#     "Sensitivity", legend "ROC"/"Reference") instead of 3 covariate-specific curves
#     ("At 1"/"At 2"/"At 3", "False-positive rate"/"True-positive rate (ROC)").
#   - Ex 2: rocreg probit ... ml cluster(id) on dp fails to converge.
#   - Ex 3: rocreg probit ... cluster(id) nobstrata ctrlfprall on dp fails to converge.
#   - Ex 4: rocreg noboot prints "Bootstrap results / Replications = 0" and degenerate CI
#     instead of missing CI (.) and "ROC method : empirical" / "Status" / "Classifier"
#     metadata; rocregplot SVG uses "1 - Specificity"/"Sensitivity" labels instead of
#     "False-positive rate"/"True-positive rate (ROC)".
#   - Ex 5: rocreg status mod1 mod2 mod3, probit ml fits only mod1 with bootstrap instead of
#     ML across all 3 classifiers; rocregplot prints no ROC/invROC tables and emits 3
#     identical single-curve SVGs with no point/CI markers or classifier legend entries.

svg_count <- function(svg, tag) {
  m <- gregexpr(paste0("<", tag, "\\b"), svg, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1L] == -1L) 0L else length(m)
}

svg_path_cmds <- function(svg) {
  m <- gregexpr('<path[^>]*\\sd="([^"]+)"', svg, perl = TRUE)
  hits <- regmatches(svg, m)[[1]]
  sub('.*\\sd="([^"]+)".*', "\\1", hits, perl = TRUE)
}

expect_svg_basic_roc_axes <- function(svg, label) {
  expect_true(svg_count(svg, "svg") >= 1L, info = paste(label, "missing <svg> root"))
  expect_true(svg_count(svg, "line") >= 2L, info = paste(label, "missing axis <line> elements"))
  for (tick in c(">0<", ">0.2<", ">0.4<", ">0.6<", ">0.8<", ">1<")) {
    expect_true(grepl(tick, svg, fixed = TRUE), info = paste(label, "missing axis tick", tick))
  }
}

test_that("rocregplot Ex 1: nnhs probit covariate-specific ROC curves at1/at2/at3", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1, replace)",
      "rocregplot, at1(currage=30) at2(currage=40) at3(currage=50)",
      "graph export rocregplot.svg, replace"
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "rocregplot.svg")
  svg <- paste(readLines(file.path(res$workdir, "rocregplot.svg"), warn = FALSE), collapse = "\n")
  expect_svg_basic_roc_axes(svg, "rocregplot.svg")
  paths <- svg_path_cmds(svg)
  expect_gte(
    length(paths), 4L,
    label = "rocregplot.svg should contain 3 covariate-specific ROC curves plus reference line"
  )
  expect_true(all(grepl("^M ", paths)), info = "rocregplot.svg paths should start with M command")
  expect_true(grepl("False-positive rate", svg, fixed = TRUE), info = "rocregplot.svg missing manual x-axis title 'False-positive rate'")
  expect_true(grepl("True-positive rate (ROC)", svg, fixed = TRUE), info = "rocregplot.svg missing manual y-axis title 'True-positive rate (ROC)'")
  for (lbl in c("At 1", "At 2", "At 3")) {
    expect_true(grepl(lbl, svg, fixed = TRUE), info = paste("rocregplot.svg missing legend entry:", lbl))
  }
})

test_that("rocregplot Ex 2: dp ML ROC with roc(.7), roc(.2), invroc(.5), and testnl", {
  res <- run_manual_example(
    c(
      'use "dp.dta", clear',
      "rocreg d nsnr, probit ctrlcov(xf xl) roccov(xf xl xd) ml cluster(id)",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) roc(.7)",
      "graph export dp_ml_roc7.svg, replace",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) roc(.2)",
      "graph export dp_ml_roc2.svg, replace",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) invroc(.5)",
      "graph export dp_ml_invroc5.svg, replace",
      "testnl normal(_b[i_cons]+10.01*_b[xf]+5.5*_b[xl] +.5*_b[xd]+_b[s_cons]*invnormal(.7)) = normal(_b[i_cons]+10.01*_b[xf]+6.5*_b[xl] + 4*_b[xd]+_b[s_cons]*invnormal(.7))",
      "testnl normal((invnormal(.5)-(_b[i_cons]+10.01*_b[xf]+5.5*_b[xl]+.5*_b[xd])) /_b[s_cons]) = normal((invnormal(.5)-(_b[i_cons]+10.01*_b[xf]+6.5*_b[xl]+4*_b[xd])) /_b[s_cons])"
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # roc(.7) Wald table (manual p. 6)
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.978951, 0.0097382, 0.9598645, 0.9980376), tol = 1e-4, label = "ML roc(.7) at1")
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.9985001, 0.0009657, 0.9966073, 1.000393), tol = 1e-4, label = "ML roc(.7) at2")
  # roc(.2) Wald table (manual p. 7)
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.7608593, 0.0510501, 0.660803, 0.8609157), tol = 1e-4, label = "ML roc(.2) at1")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.9499408, 0.0179824, 0.914696, 0.9851856), tol = 1e-4, label = "ML roc(.2) at2")
  # invroc(.5) Wald table (manual p. 8)
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0578036, 0.0198626, 0.0188736, 0.0967336), tol = 1e-4, label = "ML invroc(.5) at1")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0055624, 0.0032645, -0.0008359, 0.0119607), tol = 1e-4, label = "ML invroc(.5) at2")

  # Technical note testnl results (manual p. 9)
  expect_manual_row_approx(res, "chi2\\(1\\)\\s*=\\s*", c(4.53), tol = 0.01, label = "testnl roc(.7) chi2")
  expect_manual_row_approx(res, "Prob\\s*>\\s*chi2\\s*=\\s*", c(0.0332), tol = 1e-3, label = "testnl roc(.7) p")
  expect_manual_row_approx(res, "chi2\\(1\\)\\s*=\\s*", c(8.01), tol = 0.01, label = "testnl invroc(.5) chi2")
  expect_manual_row_approx(res, "Prob\\s*>\\s*chi2\\s*=\\s*", c(0.0046), tol = 1e-3, label = "testnl invroc(.5) p")

  # SVG checks for all three plots
  for (f in c("dp_ml_roc7.svg", "dp_ml_roc2.svg", "dp_ml_invroc5.svg")) {
    expect_manual_plot_saved(res, f)
    p <- file.path(res$workdir, f)
    if (file.exists(p)) {
      svg <- paste(readLines(p, warn = FALSE), collapse = "\n")
      expect_svg_basic_roc_axes(svg, f)
      expect_gte(length(svg_path_cmds(svg)), 3L, label = paste(f, "needs 2 curves + reference line"))
      expect_true(svg_count(svg, "circle") >= 2L || svg_count(svg, "polygon") >= 1L,
                  info = paste(f, "missing point estimate markers"))
      expect_true(grepl("At 1", svg, fixed = TRUE) && grepl("At 2", svg, fixed = TRUE),
                  info = paste(f, "missing At 1 / At 2 legend entries"))
      expect_true(grepl("False-positive rate", svg, fixed = TRUE), info = paste(f, "missing x-axis title"))
      expect_true(grepl("True-positive rate (ROC)", svg, fixed = TRUE), info = paste(f, "missing y-axis title"))
    }
  }
})

test_that("rocregplot Ex 3: dp bootstrap ROC, invROC, ROC value, and pnorm", {
  res <- run_manual_example(
    c(
      'use "dp.dta", clear',
      "rocreg d nsnr, probit ctrlcov(xf xl) roccov(xf xl xd) cluster(id) nobstrata ctrlfprall bseed(156385) breps(50) bsave(nsnrf, replace)",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) roc(.7) bfile(nsnrf)",
      "graph export dp_boot_roc7.svg, replace",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) roc(.2) bfile(nsnrf)",
      "graph export dp_boot_roc2.svg, replace",
      "rocregplot, at1(xf=10.01, xl=5.5, xd=.5) at2(xf=10.01, xl=6.5, xd=4) invroc(.5) bfile(nsnrf)",
      "graph export dp_boot_invroc5.svg, replace",
      "use nsnrf, clear",
      "generate double rocp2 = nsnr_b_i_cons + 10.01*nsnr_b_xf + 6.5*nsnr_b_xl + 4*nsnr_b_xd+nsnr_b_s_cons*invnormal(.2)",
      "replace rocp2 = normal(rocp2)",
      "pnorm rocp2",
      "graph export dp_boot_pnorm.svg, replace"
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Strict observed point estimates (manual pp. 10-12)
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.9835816), tol = 1e-4, label = "boot roc(.7) at1 obs")
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.999428), tol = 1e-4, label = "boot roc(.7) at2 obs")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.7652956), tol = 1e-4, label = "boot roc(.2) at1 obs")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.9672505), tol = 1e-4, label = "boot roc(.2) at2 obs")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0615144), tol = 1e-4, label = "boot invroc(.5) at1 obs")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0043298), tol = 1e-4, label = "boot invroc(.5) at2 obs")

  # Bootstrap Bias, SE, and Normal CI (breps=50, RNG stream tolerance)
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.9835816, 0.0026679, 0.0133583, 0.9573998, 1.009763), tol = 0.03, label = "boot roc(.7) at1 N")
  expect_manual_row_approx(res, "^\\s*\\.7\\s+", c(0.999428, 0.0001748, 0.0007784, 0.9979024, 1.000954), tol = 0.03, label = "boot roc(.7) at2 N")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.7652956, -0.006687, 0.0624187, 0.6429572, 0.8876341), tol = 0.03, label = "boot roc(.2) at1 N")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+", c(0.9672505, -0.0015124, 0.0162785, 0.9353452, 0.9991558), tol = 0.03, label = "boot roc(.2) at2 N")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0615144, 0.0012744, 0.0209516, 0.0204499, 0.1025789), tol = 0.03, label = "boot invroc(.5) at1 N")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.0043298, -0.000139, 0.003835, -0.0031867, 0.0118463), tol = 0.03, label = "boot invroc(.5) at2 N")

  for (f in c("dp_boot_roc7.svg", "dp_boot_roc2.svg", "dp_boot_invroc5.svg")) {
    expect_manual_plot_saved(res, f)
    p <- file.path(res$workdir, f)
    if (file.exists(p)) {
      svg <- paste(readLines(p, warn = FALSE), collapse = "\n")
      expect_svg_basic_roc_axes(svg, f)
      expect_gte(length(svg_path_cmds(svg)), 3L, label = paste(f, "needs 2 curves + reference line"))
      expect_true(svg_count(svg, "circle") >= 2L || svg_count(svg, "polygon") >= 1L,
                  info = paste(f, "missing point estimate markers"))
    }
  }

  expect_manual_plot_saved(res, "dp_boot_pnorm.svg")
  pp <- file.path(res$workdir, "dp_boot_pnorm.svg")
  if (file.exists(pp)) {
    psvg <- paste(readLines(pp, warn = FALSE), collapse = "\n")
    expect_true(svg_count(psvg, "circle") >= 20L, info = "dp_boot_pnorm.svg missing probability plot scatter points")
    expect_true(grepl("Normal", psvg, fixed = TRUE), info = "dp_boot_pnorm.svg missing Normal axis label")
    expect_true(grepl("Empirical", psvg, fixed = TRUE), info = "dp_boot_pnorm.svg missing Empirical axis label")
  }
})

test_that("rocregplot Ex 4: hanley nonparametric ROC exact AUC and plot", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocreg disease rating, noboot",
      "rocregplot",
      "graph export hanley_roc.svg, replace"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Nonparametric\\s+ROC\\s+estimation")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+109")
  expect_manual_output_match(res, "Control\\s+standardization:\\s*empirical")
  expect_manual_output_match(res, "ROC\\s+method\\s*:\\s*empirical")
  expect_manual_output_match(res, "Status\\s*:\\s*disease")
  expect_manual_output_match(res, "Classifier:\\s*rating")
  expect_manual_row_approx(res, "^\\s*AUC\\s+", c(0.8407708), tol = 1e-6, label = "hanley exact AUC")
  # Manual p. 15: noboot displays missing (.) for bias, std. err., and CIs
  expect_manual_output_match(res, "\\.8407708\\s+\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\(N\\)")

  expect_manual_plot_saved(res, "hanley_roc.svg")
  svg <- paste(readLines(file.path(res$workdir, "hanley_roc.svg"), warn = FALSE), collapse = "\n")
  expect_svg_basic_roc_axes(svg, "hanley_roc.svg")
  paths <- svg_path_cmds(svg)
  expect_identical(length(paths), 2L, info = "hanley_roc.svg should have ROC curve + diagonal reference line")
  expect_true(grepl("^M 75\\.00 435\\.00 L ", paths[1L]), info = "ROC curve should start at origin (0,0)")
  expect_true(grepl("L 690\\.00 30\\.00$", paths[1L]), info = "ROC curve should end at (1,1)")
  expect_gt(length(gregexpr(" L ", paths[1L], fixed = TRUE)[[1]]), 10L)
  expect_true(grepl("M 75\\.00 435\\.00 L 690\\.00 30\\.00", paths[2L]), info = "Reference line should connect (0,0) to (1,1)")
  expect_true(grepl("False-positive rate", svg, fixed = TRUE), info = "hanley_roc.svg missing manual x-axis title 'False-positive rate'")
  expect_true(grepl("True-positive rate (ROC)", svg, fixed = TRUE), info = "hanley_roc.svg missing manual y-axis title 'True-positive rate (ROC)'")
})

test_that("rocregplot Ex 5: ct2 ML marginal ROC with classvars(mod1 mod3)", {
  res <- run_manual_example(
    c(
      'use "ct2.dta", clear',
      "rocreg status mod1 mod2 mod3, probit ml",
      "rocregplot, classvars(mod1 mod3) roc(.75)",
      "graph export ct2_roc75.svg, replace",
      "rocregplot, classvars(mod1 mod3) roc(.15)",
      "graph export ct2_roc15.svg, replace",
      "rocregplot, classvars(mod1 mod3) invroc(.8)",
      "graph export ct2_invroc8.svg, replace"
    ),
    data = c("ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Printed Wald tables (manual pp. 16-18)
  expect_manual_row_approx(res, "^\\s*\\.75\\s+", c(0.9931655, 0.0069689, 0.9795067, 1.006824), tol = 1e-4, label = "ct2 roc(.75) mod1")
  expect_manual_row_approx(res, "^\\s*\\.75\\s+", c(0.9953942, 0.0043435, 0.9868811, 1.003907), tol = 1e-4, label = "ct2 roc(.75) mod3")
  expect_manual_row_approx(res, "^\\s*\\.15\\s+", c(0.7934935, 0.0801363, 0.6364292, 0.9505578), tol = 1e-4, label = "ct2 roc(.15) mod1")
  expect_manual_row_approx(res, "^\\s*\\.15\\s+", c(0.8888596, 0.0520118, 0.7869184, 0.9908008), tol = 1e-4, label = "ct2 roc(.15) mod3")
  expect_manual_row_approx(res, "^\\s*\\.8\\s+", c(0.1556435, 0.069699, 0.019036, 0.2922509), tol = 1e-4, label = "ct2 invroc(.8) mod1")
  expect_manual_row_approx(res, "^\\s*\\.8\\s+", c(0.0661719, 0.045316, -0.0226458, 0.1549896), tol = 1e-4, label = "ct2 invroc(.8) mod3")

  svgs <- list()
  for (f in c("ct2_roc75.svg", "ct2_roc15.svg", "ct2_invroc8.svg")) {
    expect_manual_plot_saved(res, f)
    svg <- paste(readLines(file.path(res$workdir, f), warn = FALSE), collapse = "\n")
    svgs[[f]] <- svg
    expect_svg_basic_roc_axes(svg, f)
    expect_gte(length(svg_path_cmds(svg)), 3L, label = paste(f, "needs mod1 + mod3 curves + reference line"))
    expect_true(svg_count(svg, "circle") >= 2L, info = paste(f, "missing empirical/point markers (<circle>)"))
    expect_true(grepl("Modality 1", svg, fixed = TRUE) && grepl("Modality 3", svg, fixed = TRUE),
                info = paste(f, "missing Modality 1 / Modality 3 legend labels"))
    expect_true(grepl("False-positive rate", svg, fixed = TRUE), info = paste(f, "missing x-axis title"))
    expect_true(grepl("True-positive rate (ROC)", svg, fixed = TRUE), info = paste(f, "missing y-axis title"))
  }
  expect_false(identical(svgs[["ct2_roc75.svg"]], svgs[["ct2_roc15.svg"]]),
               info = "roc(.75) and roc(.15) SVGs must not be identical")
  expect_false(identical(svgs[["ct2_roc15.svg"]], svgs[["ct2_invroc8.svg"]]),
               info = "roc(.15) and invroc(.8) SVGs must not be identical")
})
