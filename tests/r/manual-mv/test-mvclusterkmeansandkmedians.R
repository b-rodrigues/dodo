# Stata 19 Multivariate Statistics Reference Manual — mvclusterkmeansandkmedians
# https://www.stata.com/manuals/mvclusterkmeansandkmedians.pdf
# Commands extracted faithfully from the manual examples (19 commands).

test_that("MV manual mvclusterkmeansandkmedians: examples", {
  res <- run_manual_example(
    c(
      "use \"physed.dta\"",
      "summarize flex speed strength",
      "graph matrix flex speed strength",
      "cluster k flex speed strength, k(4) name(g4abs) s(kr(385617)) mea(abs) keepcen",
      "cluster list g4abs",
      "table g4abs",
      "list flex speed strength in 81/L, abbrev(12)",
      "drop in 81/L",
      "tabstat flex speed strength, by(g4abs) stat(min mean max)",
      "graph matrix flex speed strength, m(i) mlabel(g4abs) mlabpos(0) mlabcolor(stblue)",
      "cluster k flex speed strength, k(3) name(g3abs) start(firstk) measure(abs)",
      "cluster k flex speed strength, k(5) name(g5abs) start(random(33576)) measure(abs)",
      "table g3abs g4abs, totals(g3abs)",
      "table g5abs g4abs, totals(g5abs)",
      "use \"wclub.dta\", clear",
      "cluster kmeans bike-fish, k(5) measure(Jaccard) st(firstk) name(gr5)",
      "cluster kmed bike-fish, k(5) measure(Jaccard) st(firstk) name(kmedian5)",
      "cluster list kmedian5",
      "table gr5 kmedian5"
    ),
    data = c("physed", "wclub")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

