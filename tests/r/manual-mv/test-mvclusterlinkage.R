# Stata 19 Multivariate Statistics Reference Manual — mvclusterlinkage
# https://www.stata.com/manuals/mvclusterlinkage.pdf
# Commands extracted faithfully from the manual examples (25 commands).

test_that("MV manual mvclusterlinkage: examples", {
  res <- run_manual_example(
    c(
      "use \"labtech.dta\"",
      "cluster singlelinkage x1 x2 x3 x4, name(sngeuc)",
      "cluster list sngeuc",
      "cluster dendrogram sngeuc, xlabel(, angle(90) labsize(*.75))",
      "graph matrix x1 x2 x3 x4",
      "cluster dendrogram sngeuc, labels(labtech) xlabel(, angle(90) labsize(*.75))",
      "use \"homework.dta\", clear",
      "cluster s a1-a60, measure(matching) gen(zstub)",
      "cluster list",
      "cluster tree",
      "cluster generate grp3 = group(3)",
      "table grp3 truegrp, nototals",
      "cluster median a1-a60, measure(match) name(medlink)",
      "cluster list medlink",
      "cluster generate medgrp3 = group(3)",
      "table medgrp3 truegrp, nototals",
      "cluster ward a1-a60, measure(match) name(wardlink)",
      "cluster list wardlink",
      "cluster tree wardlink",
      "cluster generate wardgrp3 = group(3)",
      "table wardgrp3 truegrp, nototals",
      "use \"wclub.dta\", clear",
      "matrix dissimilarity clubD = , variables Jaccard dissim(oneminus)",
      "clustermat waverage clubD, name(clubwav) clear labelvar(question)",
      "cluster dendrogram clubwav, labels(question) xlabel(, angle(90) labsize(*.75)) title(Weighted-average linkage clustering) ytitle(1 - Jaccard similarity, suffix)"
    ),
    data = c("labtech", "homework", "wclub")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

