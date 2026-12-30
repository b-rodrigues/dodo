# Stata 19 Multivariate Statistics Reference Manual — mvbiplot
# https://www.stata.com/manuals/mvbiplot.pdf
# Commands extracted faithfully from the manual examples (10 commands).

test_that("MV manual mvbiplot: examples", {
  res <- run_manual_example(
    c(
      "input v1 v2 v3\n60  80 -240\n-213  66 180\n123 -186 180\n-9  38 -60\n39   2 -60\nend",
      "biplot v1 v2 v3",
      "biplot v1 v2 v3, alpha(0) mahalanobis stretch(.01) title(Simple biplot) subtitle(See figure 6.10 of Gordon (1999))",
      "generate byte group = cond(_n<3, 1, 2)",
      "list",
      "biplot v1 v2 v3, alpha(0) mahalanobis stretch(.01) title(Simple biplot) subtitle(Grouping variable group) rowover(group) row1opts(name(\"Group 1\") msymbol(O) nolabel) row2opts(name(\"Group 2\") msymbol(T) nolabel)",
      "use \"renpainters.dta\", clear",
      "list, abbrev(12)",
      "biplot composition-expression, alpha(1) stretch(10) table rowopts(name(Painters)) rowlabel(painter) colopts(name(Attributes)) title(Renaissance painters)",
      "biplot composition-expression, autoaspect alpha(1) stretch(10) ynegate rowopts(name(Painters)) rowlabel(painter) colopts(name(Attributes)) title(Renaissance painters) negcol negcolopts(name(-Attributes))"
    ),
    data = c("renpainters")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

