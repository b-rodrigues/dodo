# Stata 19 Multivariate Statistics Reference Manual — mvca
# https://www.stata.com/manuals/mvca.pdf
# Commands extracted faithfully from the manual examples (32 commands).

test_that("MV manual mvca: examples", {
  res <- run_manual_example(
    c(
      "use \"ca_smoking.dta\"",
      "tabulate rank smoking",
      "ca rank smoking",
      "ca rank smoking, dim(1)",
      "screeplot e(Sv)",
      "ca rank smoking, dim(2) compact",
      "ca, norowpoints nocolpoints plot",
      "matrix S_row = (42, 29, 20, 9)",
      "matrix rowname S_row = National",
      "matrix S_col = ( 0, 11 \\ 1, 19 \\ 5, 44 \\ 10, 78 \\ 7, 18)",
      "matrix colnames S_col = Nondrink Drink",
      "ca rank smoking, rowsupp(S_row) colsupp(S_col) plot",
      "clear",
      "input rank smoking freq\n1     1   4\n1     2   2\n1     3   3\n1     4   2\n2     1   4\n2     2   3\n2     3   7\n2     4   4\n3     1  25\n3     2  10\n3     3  12\n3     4   4\n4     1  18\n4     2  24\n4     3  33\n4     4  13\n5     1  10\n5     2   6\n5     3   7\n5     4   2\nend",
      "label value rank vl_rank",
      "label value smoking vl_smoke",
      "ca rank smoking [fw=freq]",
      "matrix F = (4,2,3,2 \\ 4,3,7,4 \\ 25,10,12,4 \\ 18,24,33,13 \\ 10,6,7,2)",
      "matrix colnames F = None Light Medium Heavy",
      "matrix rownames F = Senior_mngr Junior_mngr Senior_empl Junior_empl Secretary",
      "matlist F, border",
      "camat F, compact",
      "matrix input RandD = ( 18 19 14 14      6 \\ 12 34    4 15 31 \\ 44 33 36 58 25 \\ 37 88 67 101 40 \\ 42 20 36 28 43 \\ 90 156 107 224 176 \\ 28 50 59 88 28 \\ 165 299 120 303 407 \\ 48 128 147 62 103 \\ 484 127 342 70 28 \\ 32 46 68 37 113)",
      "matrix colnames RandD = Britain West_Germany France Italy Netherlands",
      "matrix rownames RandD = Earth_exploration Pollution Human_health Energy Agriculture Industry Space University Nonoriented Defense Other",
      "camat RandD, dim(2) norm(symm) rowname(Source) colname(Country) norowpoints nocolpoints plot",
      "clear",
      "use \"issp93.dta\"",
      "tabulate A edu",
      "label define response 1 \"++\" 2 \"+\" 3 \"+/-\" 4 \"-\" 5 \"--\"",
      "label values A response",
      "label define education 1 \"-pri\" 2 \"pri\" 3 \"-sec\" 4 \"sec\" 5 \"-ter\" 6 \"ter\"",
      "label values edu education",
      "ca A (Demo: sex edu), norowpoints nocolpoints length(2) plot norm(symmetric)"
    ),
    data = c("ca_smoking", "issp93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

