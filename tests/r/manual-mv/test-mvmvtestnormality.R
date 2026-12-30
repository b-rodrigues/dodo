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
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

