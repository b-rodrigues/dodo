# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimknnpostestimation
# https://www.stata.com/manuals/mvdiscrimknnpostestimation.pdf
# Commands extracted faithfully from the manual examples (19 commands).

test_that("MV manual mvdiscrimknnpostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"circlegrid.dta\"",
      "local rp: di %12.10f 2+sqrt(3)",
      "local rm: di %12.10f 2-sqrt(3)",
      "local functionplot (function y = sqrt(3-(x+2)^2) - 2, lpat(solid) range(-'rp' -'rm')) (function y = -sqrt(3-(x+2)^2) - 2, lpat(solid) range(-'rp' -'rm')) (function y = sqrt(3-(x-2)^2) + 2, lpat(solid) range(-'rm' 'rp')) (function y = -sqrt(3-(x-2)^2) + 2, lpat(solid) range(-'rm' 'rp')) (function y = sqrt(3-(x+2)^2) + 2, lpat(solid) range(-'rp' -'rm')) (function y = -sqrt(3-(x+2)^2) + 2, lpat(solid) range(-'rp' -'rm')) (function y = sqrt(3-(x-2)^2) - 2, lpat(solid) range( 'rm' 'rp')) (function y = -sqrt(3-(x-2)^2) - 2, lpat(solid) range( 'rm' 'rp'))",
      "local graphopts aspectratio(1) legend(order(1 \"Group 1\" 2 \"Group 2\" 3 \"Group 3\"))",
      "twoway (scatter y x if group==1) (scatter y x if group==2) (scatter y x if group==3) 'functionplot' , 'graphopts' name(original, replace) title(\"Training data\")",
      "discrim knn x y, group(group) k(3) priors(proportional) notable lootable",
      "predict cknn, looclass priors(equal)",
      "twoway (scatter y x if cknn==1) (scatter y x if cknn==2) (scatter y x if cknn==3) 'functionplot' , 'graphopts' name(KNN, replace) title(\"KNN classification\")",
      "estat list, misclass class(noclass looclass) pr(nopr loopr) priors(equal)",
      "predict pr*, loopr priors(equal)",
      "list group cknn pr* if missing(cknn)",
      "clear",
      "set obs 500",
      "set seed 314159265",
      "generate x = 8*runiform() - 4",
      "generate y = 8*runiform() - 4",
      "predict cknn, class",
      "twoway (scatter y x if cknn==1) (scatter y x if cknn==2) (scatter y x if cknn==3) 'functionplot', 'graphopts' name(KNN2, replace) title(\"Out-of-sample KNN classification\", span)"
    ),
    data = c("circlegrid")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

