# Stata 19 Multivariate Statistics Reference Manual — mvclustermat
# https://www.stata.com/manuals/mvclustermat.pdf
# Commands extracted faithfully from the manual examples (27 commands).

test_that("MV manual mvclustermat: examples", {
  res <- run_manual_example(
    c(
      "input str13 science\nAstronomy\nBiology\nChemistry\nComputer sci.\nEconomics\nGeography\nHistory\nMathematics\nMedicine\nPhysics\nPsychology\nend",
      "generate str4 shortsci = substr(science,1,4)",
      "matrix input D = ( 0.00 7.86 0.00 6.50 2.93 0.00 5.00 6.86 6.50 0.00 8.00 8.14 8.21 4.79 0.00 4.29 7.00 7.64 7.71 5.93 0.00 8.07 8.14 8.71 8.57 5.86 3.86 0.00 3.64 7.14 4.43 1.43 3.57 7.07 9.07 0.00 8.21 2.50 2.93 6.36 8.43 7.86 8.43 6.29 0.00 2.71 5.21 4.57 4.21 8.36 7.29 8.64 2.21 5.07 0.00 9.36 5.57 7.29 7.21 6.86 8.29 7.64 8.71 3.79 8.64 0.00 )",
      "clustermat completelinkage D, shape(lower) add name(complink)",
      "cluster dendrogram complink, labels(shortsci) title(Complete-linkage clustering) ytitle(\"Subjective dissimilarity\" \"0 = Same, 10 = Very different\")",
      "use \"iris.dta\", clear",
      "summarize seplen sepwid petlen petwid",
      "matrix dissimilarity irisD = seplen sepwid petlen petwid, L1",
      "egen rtot = rowtotal(seplen sepwid petlen petwid)",
      "forvalues a = 1/150 {\nforvalues b = 1/150 {\nmat irisD[`a',`b'] = irisD[`a',`b']/(rtot[`a']+rtot[`b'])\n}\n}",
      "matlist irisD[1..5,1..5]",
      "clustermat averagelink irisD, name(iris) add",
      "clustermat stop, variables(seplen sepwid petlen petwid)",
      "clustermat stop, variables(seplen sepwid petlen petwid) rule(duda)",
      "cluster generate g = groups(2/6)",
      "tabulate g2 iris",
      "tabulate g3 iris",
      "tabulate g4 iris",
      "tabulate g5 iris",
      "tabulate g6 iris",
      "use \"wclub.dta\", clear",
      "describe",
      "matrix dissimilarity clubD = , variables Jaccard dissim(oneminus)",
      "matlist clubD[1..5,1..5]",
      "clustermat singlelink clubD, name(club) clear labelvar(question)",
      "describe",
      "cluster dendrogram club, labels(question) xlabel(, angle(90) labsize(*.75)) title(Single-linkage clustering) ytitle(1 - Jaccard similarity, suffix)"
    ),
    data = c("iris", "wclub")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

