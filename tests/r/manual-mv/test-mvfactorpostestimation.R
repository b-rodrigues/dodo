# Stata 19 Multivariate Statistics Reference Manual — mvfactorpostestimation
# https://www.stata.com/manuals/mvfactorpostestimation.pdf
# Commands extracted faithfully from the manual examples (54 commands).

test_that("MV manual mvfactorpostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"bg2.dta\"",
      "quietly factor bg2cost1-bg2cost6, factors(2) ml",
      "estat smc",
      "estat factors",
      "estat structure",
      "estat residuals, obs fit",
      "estat residuals, sres",
      "use \"sp2.dta\"",
      "factor ghp31-ghp05, pcf",
      "screeplot, mean",
      "loadingplot, xline(0) yline(0) aspect(1) note(Unrotated principal factors)",
      "loadingplot, factors(3) combined xline(0) yline(0) aspect(1) xlabel(-0.8(0.4)0.8) ylabel(-0.8(0.4)0.8)",
      "scoreplot, msymbol(smcircle) msize(tiny)",
      "plotcmd , norotated name(name1)",
      "plotcmd , name(name2)",
      "plotcmd, norotated saving(name1)",
      "plotcmd, saving(name2)",
      "graph combine name1.gph name2.gph",
      "use \"bg2.dta\", clear",
      "quietly factor bg2cost1-bg2cost6, pcf factors(2)",
      "rotate",
      "use \"sp2.dta\"",
      "describe",
      "factor ghp31-ghp05, factors(3)",
      "rotate, varimax",
      "factor ghp31-ghp05, factors(2)",
      "rotate, oblimin oblique",
      "estat rotatecompare",
      "estat common",
      "use \"autofull.dta\"",
      "factor headroom rear_seat trunk",
      "predict f1",
      "table foreign, statistic(mean f1) statistic(sd f1)",
      "generate roomidx = (f1/.88041161)*10 + 100",
      "table foreign, statistic(mean roomidx) statistic(sd roomidx) statistic(freq) nformat(%9.2f)",
      "sort roomidx",
      "list fullname roomidx in l",
      "drop _all",
      "set seed 12345",
      "set obs 10000",
      "generate ftrue = rnormal()",
      "generate x1 = .4*ftrue + sqrt(.84)*rnormal()",
      "generate x2 = .6*ftrue + sqrt(.64)*rnormal()",
      "generate x3 = .8*ftrue + sqrt(.36)*rnormal()",
      "summarize x1 x2 x3",
      "factor x1 x2 x3, ipf factors(1)",
      "predict freg",
      "predict fbar, bartlett",
      "regress freg ftrue",
      "regress fbar ftrue",
      "generate dbar = (fbar - ftrue)^2",
      "generate dreg = (freg - ftrue)^2",
      "summarize ftrue fbar freg dbar dreg",
      "correlate freg fbar ftrue"
    ),
    data = c("bg2", "sp2", "autofull")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

