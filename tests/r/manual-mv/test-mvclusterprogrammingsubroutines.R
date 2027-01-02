# Stata 19 Multivariate Statistics Reference Manual — mvclusterprogrammingsubroutines
# https://www.stata.com/manuals/mvclusterprogrammingsubroutines.pdf
# Commands extracted faithfully from the manual examples (8 commands).

test_that("MV manual mvclusterprogrammingsubroutines: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "cluster kmeans gear head tr, L1 k(5) name(cl1) start(krandom(55234)) gen(cl1gvar)",
      "cluster kmeans tr tu mpg, L(1.5) k(5) name(cl2) start(krandom(22132)) gen(gvar2)",
      "cluster list, type method dissim var",
      "use \"homework.dta\", clear",
      "cluster a a1-a60, measure(match) name(alink)",
      "cluster stop alink, rule(calinski) groups(2/5)"
    ),
    data = c("auto", "homework")
  )
  expect_identical(res$status, 0L, info = res$output)
})

