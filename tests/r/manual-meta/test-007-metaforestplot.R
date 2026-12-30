# Stata 19 Meta-Analysis Reference Manual — meta forestplot
# https://www.stata.com/manuals/metametaforestplot.pdf
#
# Examples 1-18: binary, subgroup, cumulative (incl. by/descending),
# leave-one-out, precomputed ES + ref lines, multiple subgroups, column order &
# crop, transform(efficacy), cibind(parentheses), xscale/xlabel/insidemarker,
# predinterval, robias() (StataNow), custom columns, single proportion,
# plotregion margin, custom text, and bivariate forestplot (StataNow).

test_that("meta forestplot examples 1-4 and 7-11: BCG forest plots", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta forestplot",
      'graph export "fp_ex1.svg", replace',
      "meta forestplot, subgroup(alloc) eform",
      'graph export "fp_ex2.svg", replace',
      "meta forestplot, cumulative(latitude) rr",
      'graph export "fp_ex3a.svg", replace',
      "meta forestplot, cumulative(latitude, by(alloc) descending) rr",
      'graph export "fp_ex3b.svg", replace',
      "meta forestplot, leaveoneout rr",
      'graph export "fp_ex4.svg", replace',
      "meta update, nometashow",
      "meta forestplot _id _esci _weight _plot, crop(-2 .)",
      'graph export "fp_ex7.svg", replace',
      "meta forestplot, transform(Vaccine efficacy: efficacy)",
      'graph export "fp_ex8.svg", replace',
      "meta forestplot, eform cibind(parentheses)",
      'graph export "fp_ex9.svg", replace',
      "meta forest, eform xscale(range(.125 8)) xlabel(#7) insidemarker",
      'graph export "fp_ex10.svg", replace',
      "meta forest, eform predinterval",
      'graph export "fp_ex11.svg", replace',
      "meta forest _id _esci _plot _weight latitude, nullrefline",
      'graph export "fp_ex13.svg", replace'
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)
  for (fn in c("fp_ex1.svg", "fp_ex2.svg", "fp_ex3a.svg", "fp_ex3b.svg", "fp_ex4.svg",
               "fp_ex7.svg", "fp_ex8.svg", "fp_ex9.svg", "fp_ex10.svg", "fp_ex11.svg", "fp_ex13.svg")) {
    expect_manual_plot_saved(res, fn)
  }
})

test_that("meta forestplot examples 5-6, 12, 14-15, and 18: pupiliq, robias, proportion, bivariate", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "meta forestplot, nullrefline esrefline",
      'graph export "fp_ex5.svg", replace',
      "meta forestplot, subgroup(week1 tester)",
      'graph export "fp_ex6.svg", replace',
      'use "bcgsetrob.dta", clear',
      "meta forest, robias(rob_a rob_b rob_c rob_d rob_e)",
      'graph export "fp_ex12a.svg", replace',
      "meta forest, robias(rob_a rob_b rob_c rob_d rob_e, nosymbol orisk(rob_o))",
      'graph export "fp_ex12b.svg", replace',
      'use "miller1978.dta", clear',
      "meta esize ndeaths pensize",
      "meta forestplot, proportion",
      'graph export "fp_ex14.svg", replace',
      'use "metaesprop.dta", clear',
      "meta esize nsucc ssize, nometashow",
      "meta forestplot, proportion columnopts(_plot, plotregion(margin(right)))",
      'graph export "fp_ex15.svg", replace',
      'use "periodontal.dta", clear',
      "qui meta mvregress y1 y2, wcovvariables(v11 v12 v22)",
      "matrix A = r(table)",
      "forvalues k = 1/2 {",
      "  qui meta set y`k' s`k', studylabel(trial) nometashow",
      "  clonevar es`k' = _meta_es",
      "  clonevar ciu`k' = _meta_ciu",
      "  clonevar cil`k' = _meta_cil",
      "}",
      "local opts noohomtest noohetstats noosigtest",
      "local plotopts1 xlabel(, format(%2.1f)) plotregion(margin(right)) xline(`=A[1,1]')",
      "local plotopts2 xlabel(, format(%2.1f)) xline(`=A[1,2]')",
      'local ttl "Mean improvement (mm)"',
      'meta forest _id, plot(es1 cil1 ciu1, overall(`=A[1,1]\' `=A[5,1]\' `=A[6,1]\') title("Probing depth") xtitle("`ttl\'") `plotopts1\') plot(es2 cil2 ciu2, overall(`=A[1,2]\' `=A[5,2]\' `=A[6,2]\') title("Attachment level") xtitle("`ttl\'") `plotopts2\') `opts\'',
      'graph export "fp_ex18.svg", replace'
    ),
    data = c("pupiliqset", "bcgsetrob", "miller1978", "metaesprop", "periodontal")
  )

  expect_identical(res$status, 0L, info = res$output)
  for (fn in c("fp_ex5.svg", "fp_ex6.svg", "fp_ex12a.svg", "fp_ex12b.svg",
               "fp_ex14.svg", "fp_ex15.svg", "fp_ex18.svg")) {
    expect_manual_plot_saved(res, fn)
  }
  svg18 <- paste(readLines(file.path(res$workdir, "fp_ex18.svg"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr('class="forest-panel"', svg18, fixed = TRUE)[[1]]), 2L)
  expect_true(grepl('viewBox="0 0 1440 ', svg18, fixed = TRUE))
  expect_true(grepl('transform="translate(720.0, 0)"', svg18, fixed = TRUE))
  expect_true(grepl("Probing depth", svg18, fixed = TRUE))
  expect_true(grepl("Attachment level", svg18, fixed = TRUE))
  # Verify panels plot distinct outcomes (overall ~0.35 vs ~0.19) rather than cloning one panel
  panels <- strsplit(svg18, 'class="forest-panel"', fixed = TRUE)[[1]][-1]
  expect_equal(length(panels), 2L)
  expect_true(grepl("0\\.35", panels[1]) && !grepl("0\\.19", panels[1]))
  expect_true(grepl("0\\.19", panels[2]) && !grepl("0\\.35", panels[2]))
})

test_that("meta forestplot after meta psycorr uses icma weights", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) studylabel(studylbl)",
      "meta forestplot",
      'display "FP_PSY_THETA=" r(theta)',
      'graph export "fp_psy.svg", replace'
    ),
    data = "mapsycorr_uvirr"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "FP_PSY_THETA", 0.3264477, tol = 1e-3)
  expect_manual_plot_saved(res, "fp_psy.svg")
})
