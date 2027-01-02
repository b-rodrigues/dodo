# Stata 19 Multivariate Statistics Reference Manual — mvmvtestnormality
# https://www.stata.com/manuals/mvmvtestnormality.pdf
# Commands extracted faithfully from the manual examples (7 commands).

test_that("MV manual mvmvtestnormality: examples", {
  res <- run_manual_example(
    c(
      "use \"iris.dta\"",
      "kdensity petlen if iris==1, name(petlen, replace) title(Petal length)",
      "kdensity petwid if iris==1, name(petwid, replace) title(Petal width)",
      "kdensity sepwid if iris==1, name(sepwid, replace) title(Sepal width)",
      "kdensity seplen if iris==1, name(seplen, replace) title(Sepal length)",
      "graph combine petlen petwid seplen sepwid, title(\"Iris setosa data\")",
      "mvtest norm pet* sep* if iris==1, bivariate univariate stats(all)"
    ),
    data = c("iris")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mardia mSkewness\\s*=\\s*3\\.079721\\s+chi2\\(20\\)\\s*=\\s*27\\.860\\s+Prob>chi2\\s*=\\s*0\\.1128")
  expect_manual_output_match(res, "Mardia mKurtosis\\s*=\\s*26\\.53766\\s+chi2\\(1\\)\\s*=\\s*1\\.677\\s+Prob>chi2\\s*=\\s*0\\.1953")
  expect_manual_output_match(res, "Henze-Zirkler\\s*=\\s*0\\.9488453\\s+chi2\\(1\\)\\s*=\\s*2\\.707\\s+Prob>chi2\\s*=\\s*0\\.0999")
  expect_manual_output_match(res, "Doornik-Hansen\\s+chi2\\(8\\)\\s*=\\s*24\\.414\\s+Prob>chi2\\s*=\\s*0\\.0020")
})

