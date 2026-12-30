# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimlogisticpostestimation
# https://www.stata.com/manuals/mvdiscrimlogisticpostestimation.pdf
# Commands extracted faithfully from the manual examples (11 commands).

test_that("MV manual mvdiscrimlogisticpostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"senile.dta\"",
      "discrim logistic sim pc, group(sf) priors(proportional) notable nolog",
      "estat errorrate, pp",
      "estat errorrate, pp priors(equal)",
      "predict prob0 prob1, pr",
      "generate newgrp = 1",
      "replace newgrp = 0 if prob1 <= 0.35",
      "replace newgrp = 2 if prob1 >= 0.66",
      "label define newgrp 0 \"No-SF\" 1 \"Uncertain\" 2 \"SF\"",
      "label values newgrp newgrp",
      "tabulate sf newgrp"
    ),
    data = c("senile")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

