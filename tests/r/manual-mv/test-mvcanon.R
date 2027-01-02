# Stata 19 Multivariate Statistics Reference Manual — mvcanon
# https://www.stata.com/manuals/mvcanon.pdf
# Commands extracted faithfully from the manual examples (3 commands).

test_that("MV manual mvcanon: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "canon (length weight headroom trunk) (displ mpg gear_ratio turn)",
      "canon, stdcoef notests"
    ),
    data = c("auto")
  )
  expect_identical(res$status, 0L, info = res$output)
})

