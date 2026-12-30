# Stata 19 Multivariate Statistics Reference Manual — mvclusterdendrogram
# https://www.stata.com/manuals/mvclusterdendrogram.pdf
# Commands extracted faithfully from the manual examples (8 commands).

test_that("MV manual mvclusterdendrogram: examples", {
  res <- run_manual_example(
    c(
      "use \"labtech.dta\"",
      "cluster completelinkage x1 x2 x3 x4, name(L2clnk)",
      "cluster dendrogram L2clnk, labels(labtech) xlabel(, angle(90) labsize(*.75))",
      "cluster dendrogram L2clnk, quick labels(labtech) xlabel(, angle(90) labsize(*.75))",
      "cluster generate g3 = group(3)",
      "cluster tree if g3==3",
      "cluster tree, cutn(15) showcount",
      "cluster tree, cutvalue(75.3) countprefix(\"(\") countsuffix(\" obs)\") countinline ylabel(, angle(0)) horizontal"
    ),
    data = c("labtech")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

