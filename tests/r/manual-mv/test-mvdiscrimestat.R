# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimestat
# https://www.stata.com/manuals/mvdiscrimestat.pdf
# Commands extracted faithfully from the manual examples (25 commands).

test_that("MV manual mvdiscrimestat: examples", {
  res <- run_manual_example(
    c(
      "use \"iris.dta\"",
      "discrim lda seplen sepwid petlen petwid, group(iris) notable",
      "estat summarize",
      "estat grsummarize",
      "estat grsummarize, min max",
      "estat grsummarize, min(%4.1f) max(%4.1f) transpose",
      "graph box seplen, over(iris) name(sl)",
      "graph box sepwid, over(iris) name(sw)",
      "graph box petlen, over(iris) name(pl)",
      "graph box petwid, over(iris) name(pw)",
      "graph combine sl sw pl pw, title(Characteristics of three iris species)",
      "use \"lawnmower2.dta\"",
      "discrim lda income lotsize, group(owner) notable",
      "estat list, class(loo) pr(loo) misclassified",
      "estat list if income > 110, varlist",
      "estat list if income > 110, sep(0) class(looclass noclass nostar) pr(loopr nopr) varlist noobs",
      "use \"head.dta\"",
      "discrim qda wdim circum fbeye eyehd earhd jaw, group(group)",
      "estat errorrate",
      "estat errorrate, pp",
      "estat classtable, loo nopercents nopriors nototals",
      "estat err, loo nopriors",
      "estat err, loo pp(unstratified)",
      "estat classtable, probabilities nopriors",
      "estat error, pp priors(.2, .1, .7)"
    ),
    data = c("iris", "lawnmower2", "head")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

