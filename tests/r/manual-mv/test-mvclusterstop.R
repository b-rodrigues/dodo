# Stata 19 Multivariate Statistics Reference Manual — mvclusterstop
# https://www.stata.com/manuals/mvclusterstop.pdf
# Commands extracted faithfully from the manual examples (16 commands).

test_that("MV manual mvclusterstop: examples", {
  res <- run_manual_example(
    c(
      "use \"physed.dta\"",
      "cluster kmed flex speed strength, k(3) name(kmed3) measure(abs) start(lastk)",
      "cluster kmed flex speed strength, k(4) name(kmed4) measure(abs) start(kr(93947))",
      "cluster kmed flex speed strength, k(5) name(kmed5) measure(abs) start(prand(16872))",
      "cluster stop kmed3",
      "cluster stop kmed4",
      "cluster stop kmed5",
      "cluster averagelink flex speed strength, name(avglnk)",
      "cluster tree avglnk, xlabel(, angle(90) labsize(*.5))",
      "cluster gen avgg = groups(4/5), name(avglnk)",
      "table kmed4 avgg4, nototals",
      "table kmed5 avgg5, nototals",
      "cluster stop avglnk, rule(calinski)",
      "cluster stop avglnk",
      "cluster stop",
      "cluster stop avglnk, rule(duda) groups(1/10)"
    ),
    data = c("physed")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

