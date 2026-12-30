# Stata 19 Multivariate Statistics Reference Manual — mvmatrixdissimilarity
# https://www.stata.com/manuals/mvmatrixdissimilarity.pdf
# Commands extracted faithfully from the manual examples (17 commands).

test_that("MV manual mvmatrixdissimilarity: examples", {
  res <- run_manual_example(
    c(
      "use \"labtech.dta\"",
      "matrix dissim D = x1 x2 x3 x4 if labtech==\"Bill\" in 1/25, canberra",
      "matrix list D",
      "use \"homework.dta\"",
      "matrix dissim Avars = a*, variables matching dissim(oneminus) allbinary",
      "matrix subA = Avars[1..5,1..5]",
      "matrix list subA",
      "clustermat averagelinkage Avars, clear",
      "cluster generate g5 = groups(5)",
      "table g5",
      "list g5 if g5==5",
      "use \"gower.dta\", clear",
      "list",
      "matrix dissimilarity matL2 = b* x*, L2",
      "matlist matL2, format(%8.3f)",
      "matrix dissimilarity matgow = b1 b2 x1 x2, gower",
      "matlist matgow, format(%8.3f)"
    ),
    data = c("labtech", "homework", "gower")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

