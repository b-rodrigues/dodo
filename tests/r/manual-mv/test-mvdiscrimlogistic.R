# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimlogistic
# https://www.stata.com/manuals/mvdiscrimlogistic.pdf
# Commands extracted faithfully from the manual examples (5 commands).

test_that("MV manual mvdiscrimlogistic: examples", {
  res <- run_manual_example(
    c(
      "use \"senile.dta\"",
      "discrim logistic sim pc, group(sf) priors(proportional)",
      "estat list, misclassified varlist",
      "use \"head.dta\"",
      "discrim logistic wdim circum fbeye eyehd earhd jaw, group(group)"
    ),
    data = c("senile", "head")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

