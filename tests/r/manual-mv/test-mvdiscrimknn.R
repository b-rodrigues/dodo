# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimknn
# https://www.stata.com/manuals/mvdiscrimknn.pdf
# Commands extracted faithfully from the manual examples (33 commands).

test_that("MV manual mvdiscrimknn: examples", {
  res <- run_manual_example(
    c(
      "set seed 98712321",
      "set obs 500",
      "generate x = 8*runiform() - 4",
      "generate y = 8*runiform() - 4",
      "generate group = 1",
      "replace group = 2 if (y+2)^2 + (x+2)^2 <= 2",
      "replace group = 2 if (y-2)^2 + (x-2)^2 <= 2",
      "replace group = 3 if (y+2)^2 + (x-2)^2 <= 2",
      "replace group = 3 if (y-2)^2 + (x+2)^2 <= 2",
      "local rp : di %12.10f 2+sqrt(2)",
      "local rm : di %12.10f 2-sqrt(2)",
      "local functionplot (function y = sqrt(2-(x+2)^2) - 2, lpat(solid) range(-'rp' -'rm')) (function y = -sqrt(2-(x+2)^2) - 2, lpat(solid) range(-'rp' -'rm')) (function y = sqrt(2-(x-2)^2) + 2, lpat(solid) range(-'rm' 'rp')) (function y = -sqrt(2-(x-2)^2) + 2, lpat(solid) range(-'rm' 'rp')) (function y = sqrt(2-(x+2)^2) + 2, lpat(solid) range(-'rp' -'rm')) (function y = -sqrt(2-(x+2)^2) + 2, lpat(solid) range(-'rp' -'rm')) (function y = sqrt(2-(x-2)^2) - 2, lpat(solid) range( 'rm' 'rp')) (function y = -sqrt(2-(x-2)^2) - 2, lpat(solid) range( 'rm' 'rp'))",
      "local graphopts aspectratio(1) legend(order(1 \"Group 1\" 2 \"Group 2\" 3 \"Group 3\"))",
      "twoway (scatter y x if group==1) (scatter y x if group==2) (scatter y x if group==3) 'functionplot' , 'graphopts' name(original, replace) title(\"Training data\")",
      "discrim lda x y, group(group) notable lootable priors(proportional)",
      "discrim qda x y, group(group) notable lootable priors(proportional)",
      "discrim knn x y, group(group) k(7) notable lootable priors(proportional)",
      "predict cknn, looclass",
      "twoway (scatter y x if cknn==1 ) (scatter y x if cknn ==2) (scatter y x if cknn ==3) 'functionplot', 'graphopts' name(knn, replace) title(\"KNN LOO classification\")",
      "use \"head.dta\", clear",
      "discrim knn wdim-jaw, k(5) group(group) mahalanobis",
      "estat errorrate",
      "discrim knn wdim-jaw, k(5) group(group) mahalanobis ties(nearest)",
      "use \"mushroom.dta\"",
      "tabulate habitat poison",
      "set seed 12345678",
      "generate u = runiform()",
      "sort u",
      "discrim knn ibn.population ibn.habitat ibn.bruises ibn.capshape ibn.capsurface ibn.capcolor in 1/2000, k(15) group(poison) measure(dice)",
      "estat classtable in 1/2000, priors(.09, .91)",
      "predict cpoison, classification priors(.09, .91)",
      "label values cpoison poison",
      "tabulate poison cpoison"
    ),
    data = c("head", "mushroom")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

