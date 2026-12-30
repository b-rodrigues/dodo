# Stata 19 Multivariate Statistics Reference Manual — mvclustergenerate
# https://www.stata.com/manuals/mvclustergenerate.pdf
# Commands extracted faithfully from the manual examples (21 commands).

test_that("MV manual mvclustergenerate: examples", {
  res <- run_manual_example(
    c(
      "use \"labtech.dta\"",
      "cluster completelinkage x1 x2 x3 x4, name(L2clnk)",
      "cluster dendrogram L2clnk, xlabel(, angle(90) labsize(*.75))",
      "cluster generate g2 = group(2), name(L2clnk)",
      "codebook g2",
      "by g2, sort: summarize x*",
      "cluster generate g2cut = cut(200)",
      "table g2 g2cut, nototals",
      "cluster generate z = cut(105.2)",
      "codebook z, tabulate(20)",
      "cluster generate gp = gr(3/12)",
      "summarize gp*",
      "use \"homework.dta\", clear",
      "cluster singlelinkage a1-a60, measure(matching)",
      "cluster tree",
      "cluster generate g4 = group(4)",
      "cluster generate more4 = gr(4), ties(more)",
      "cluster generate less4 = gr(4), ties(fewer)",
      "summarize more4 less4",
      "cluster generate group = gr(4/20), ties(skip)",
      "summarize group*"
    ),
    data = c("labtech", "homework")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

