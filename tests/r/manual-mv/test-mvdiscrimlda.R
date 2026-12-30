# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimlda
# https://www.stata.com/manuals/mvdiscrimlda.pdf
# Commands extracted faithfully from the manual examples (14 commands).

test_that("MV manual mvdiscrimlda: examples", {
  res <- run_manual_example(
    c(
      "use \"twogroup.dta\"",
      "discrim lda y x, group(group) notable",
      "estat loadings, unstandardized",
      "estat loadings, standardized",
      "estat structure",
      "discrim lda y x, group(group)",
      "estat list, varlist misclassified",
      "use \"iris.dta\"",
      "discrim lda seplen sepwid petlen petwid, group(iris)",
      "estat list, misclassified",
      "estat loadings, unstandardized standardized",
      "loadingplot",
      "label language oneletter",
      "scoreplot, msymbol(i) note(\"S = Iris setosa, C = Iris versicolor, V = Iris virginica\")"
    ),
    data = c("twogroup", "iris")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

