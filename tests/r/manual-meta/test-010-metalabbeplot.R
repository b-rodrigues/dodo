# Stata 19 Meta-Analysis Reference Manual — meta labbeplot
# https://www.stata.com/manuals/metametalabbeplot.pdf
#
# Examples 1-3: basic L'Abbe plot, custom legend, labeling trials with addplot().

test_that("meta labbeplot examples 1-3", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta labbeplot",
      'display "EX1_THETA=" r(theta)',
      'display "EX1_XMIN=" r(xmin)',
      'display "EX1_XMAX=" r(xmax)',
      'display "EX1_YMIN=" r(ymin)',
      'display "EX1_YMAX=" r(ymax)',
      'graph export "labbe_ex1.svg", replace',
      "meta labbeplot, legend(symxsize(*0.6) position(10) ring(0) region(lcolor(black)))",
      'graph export "labbe_ex2.svg", replace',
      "generate double lnriskt = ln(npost/(npost + nnegt))",
      "generate double lnriskc = ln(nposc/(nposc + nnegc))",
      "local opts msymbol(none) mlabel(trial) mlabpos(6) mlabcolor(stblue)",
      'meta labbeplot, addplot(scatter lnriskt lnriskc, `opts\' legend(order(1 2 3)))',
      'graph export "labbe_ex3.svg", replace',
      "meta labbeplot, random(reml) reweighted",
      'graph export "labbe_re.svg", replace'
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "EX1_THETA")))
  expect_true(manual_num(res, "EX1_XMAX") > manual_num(res, "EX1_XMIN"))
  expect_true(manual_num(res, "EX1_YMAX") > manual_num(res, "EX1_YMIN"))
  for (fn in c("labbe_ex1.svg", "labbe_ex2.svg", "labbe_ex3.svg", "labbe_re.svg")) {
    expect_manual_plot_saved(res, fn)
  }
  svg1 <- paste(readLines(file.path(res$workdir, "labbe_ex1.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl('class="labbe-pooled-curve"', svg1, fixed = TRUE))
})

test_that("meta labbeplot esize(rdiff) override and null-effect curve geometry", {
  # 1. Verify esize(rdiff) pools on the risk-difference scale, not declared lnrratio
  res_rd <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta labbeplot, esize(rdiff)",
      'display "LABBE_RD_THETA=" r(theta)',
      "meta esize npost nnegt nposc nnegc, esize(rdiff)",
      "meta summarize",
      'display "SUM_RD_THETA=" r(theta)'
    ),
    data = "bcgset"
  )
  expect_identical(res_rd$status, 0L, info = res_rd$output)
  expect_manual_num_approx(res_rd, "LABBE_RD_THETA", manual_num(res_rd, "SUM_RD_THETA"), tol = 1e-6)

  # 2. Exact null-effect dataset with max(p_T) = 0.35 != max(p_C) = 0.60:
  # Study 1: a=540, b=1260, c=1080, d=720 (p_T=0.30, p_C=0.60, rd=-0.30, v=0.00025)
  # Study 2: a=385, b=715,  c=55,   d=1045 (p_T=0.35, p_C=0.05, rd=+0.30, v=0.00025)
  res_null <- run_manual_example(
    c(
      "clear",
      "input double a b c d",
      "540 1260 1080 720",
      "385 715 55 1045",
      "end",
      "meta esize a b c d, esize(rdiff) common(invvariance)",
      "meta labbeplot",
      'display "NULL_THETA=" r(theta)',
      'graph export "labbe_null.svg", replace'
    )
  )
  expect_identical(res_null$status, 0L, info = res_null$output)
  expect_manual_num_approx(res_null, "NULL_THETA", 0.0, tol = 1e-10)
  svg_n <- paste(readLines(file.path(res_null$workdir, "labbe_null.svg"), warn = FALSE), collapse = "\n")
  # Parse diagonal dashed line (y = x) and polyline points
  m_diag <- regexec('<line x1="([0-9.]+)" y1="([0-9.]+)" x2="([0-9.]+)" y2="([0-9.]+)" stroke="#888888" stroke-width="1" stroke-dasharray="4,3"/>', svg_n)
  dg <- regmatches(svg_n, m_diag)[[1]]
  expect_equal(length(dg), 5L)
  dx1 <- as.numeric(dg[2]); dy1 <- as.numeric(dg[3]); dx2 <- as.numeric(dg[4]); dy2 <- as.numeric(dg[5])
  m_poly <- regexec('<polyline class="labbe-pooled-curve" points="([^"]+)"', svg_n)
  pg <- regmatches(svg_n, m_poly)[[1]]
  expect_equal(length(pg), 2L)
  pts <- strsplit(trimws(pg[2]), "\\s+")[[1]]
  expect_true(length(pts) >= 5L)
  for (pt in pts) {
    xy <- as.numeric(strsplit(pt, ",")[[1]])
    t <- (xy[1] - dx1) / (dx2 - dx1)
    y_diag <- dy1 + t * (dy2 - dy1)
    expect_lt(abs(xy[2] - y_diag), 0.5)
  }
})
