# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimldapostestimation
# https://www.stata.com/manuals/mvdiscrimldapostestimation.pdf
# Commands extracted faithfully from the manual examples (38 commands).

test_that("MV manual mvdiscrimldapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"rootstock.dta\"",
      "discrim lda y1 y2 y3 y4, group(rootstock) priors(.2, .2, .2, .2, .1, .1)",
      "estat classtable, probabilities loo",
      "estat errorrate, pp",
      "estat list if rootstock==4, misclassified class(loo noclass) pr(loo nopr)",
      "estat manova",
      "estat anova",
      "estat canontest",
      "estat loadings, all format(%6.2f)",
      "estat structure, format(%9.6f)",
      "estat classfunctions, format(%8.3f)",
      "screeplot",
      "loadingplot, components(3) combined msymbol(i) mlabpos(0)",
      "scoreplot, components(3) combined msymbol(i)",
      "use \"iris.dta\"",
      "discrim lda seplen sepwid petlen petwid, group(iris) notable",
      "estat grmeans",
      "estat grmeans, totalstd withinstd",
      "estat grmeans, canonical",
      "estat grdistances",
      "estat grdistances, mahalanobis(f p)",
      "estat grdistances, generalized priors(.2, .3, .5)",
      "estat covariance, within groups",
      "estat corr, p",
      "use \"lawnmower2.dta\"",
      "discrim lda lotsize income, group(owner) notable",
      "input\n. 90 20\n. 110 20\n. 130 20\nend",
      "predict grp in 25/L, class",
      "predict pr* in 25/L, pr",
      "list in 25/L",
      "use \"rootstock.dta\", clear",
      "discrim lda y1 y2 y3 y4, group(rootstock) priors(.2,.2,.2,.2,.1,.1) notable",
      "predict clscr*, clscore",
      "format clscr* %6.1f",
      "list rootstock clscr* in 1/3, noobs",
      "predict ds*, dscore",
      "format ds* %5.0g",
      "list rootstock y* ds* if ds3 < -3"
    ),
    data = c("rootstock", "iris", "lawnmower2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

