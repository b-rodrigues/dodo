# Stata 19 Multivariate Statistics Reference Manual — mvcandisc
# https://www.stata.com/manuals/mvcandisc.pdf
# Commands extracted faithfully from the manual examples (16 commands).

test_that("MV manual mvcandisc: examples", {
  res <- run_manual_example(
    c(
      "use \"head.dta\"",
      "candisc wdim circum fbeye eyehd earhd jaw, group(group)",
      "estat grsummarize",
      "label language short, new",
      "label define fball 1 \"H\" 2 \"C\" 3 \"X\"",
      "label values group fball",
      "scoreplot, msymbol(i) aspect(.625)",
      "label language default",
      "loadingplot"
    ),
    data = c("head")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Number of obs\\s*=", c(90), tol = 0)
  expect_manual_row_approx(res, "Groups\\s*=", c(3), tol = 0)
})

