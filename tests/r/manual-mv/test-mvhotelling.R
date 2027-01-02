# Stata 19 Multivariate Statistics Reference Manual — mvhotelling
# https://www.stata.com/manuals/mvhotelling.pdf
# Commands extracted faithfully from the manual examples (16 commands).

test_that("MV manual mvhotelling: examples", {
  res <- run_manual_example(
    c(
      "use \"gasexp.dta\"",
      "describe",
      "generate diff1 = ampg1 - bmpg1",
      "generate diff2 = ampg2 - bmpg2",
      "hotelling diff1 diff2",
      "ttest ampg1 = bmpg1",
      "ttest diff1 = 0",
      "hotelling diff1",
      "use \"gasexp2.dta\", clear",
      "describe",
      "tabulate additive",
      "hotelling mpg1 mpg2, by(additive)",
      "hotelling mpg1, by(additive)",
      "ttest mpg1, by(additive)",
      "regress additive mpg1 mpg2",
      "logit additive mpg1 mpg2"
    ),
    data = c("gasexp", "gasexp2")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(2,21\\)\\s*=\\s*3\\.4052")
  expect_manual_output_match(res, "Prob > F\\(2,21\\)\\s*=\\s*0\\.0524")
})

