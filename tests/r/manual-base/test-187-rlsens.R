# Stata 19 Base Reference Manual — lsens
# https://www.stata.com/manuals/rlsens.pdf
#
#   use "lbw.dta"
#   logistic low age i.race smoke ui
#   lsens
#   lsens, genprob(p) gensens(sens) genspec(spec) nograph

test_that("lsens: manual example output", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age i.race smoke ui",
      "lsens, saving(lsens.gph, replace)",
      "lsens, genprob(p) gensens(sens) genspec(spec) nograph",
      "count if !missing(p, sens, spec)",
      'display "N_SENS=" r(N)',
      "graph export lsens.svg, replace"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "lsens.svg")
  expect_gt(manual_num(res, "N_SENS"), 0)
})

