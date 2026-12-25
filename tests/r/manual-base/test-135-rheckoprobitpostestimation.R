# Stata 19 Base Reference Manual — heckoprobit postestimation
# https://www.stata.com/manuals/rheckoprobitpostestimation.pdf
#
# Example 1 fits a robust ordered probit selection model on womensat.dta and
# estimates the average marginal effect of education on each satisfaction level:
#   heckoprobit satisfaction education age,
#       select(work=education age i.married##c.children) vce(robust)
#   margins, dydx(education) vce(unconditional)

test_that("heckoprobit postestimation: manual example 1 average marginal effects", {
  res <- run_manual_example(
    c(
      'use "womensat.dta", clear',
      "heckoprobit satisfaction education age, select(work=education age i.married##c.children) vce(robust)",
      "margins, dydx(education) vce(unconditional)"
    ),
    data = "womensat"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 5,000")
  expect_manual_output_match(res, "dy/dx wrt: education")
  expect_manual_output_match(res, "1\\._predict: Pr\\(satisfaction=1\\), predict\\(pmargin outcome\\(1\\)\\)")
  expect_manual_output_match(res, "2\\._predict: Pr\\(satisfaction=2\\), predict\\(pmargin outcome\\(2\\)\\)")
  expect_manual_output_match(res, "3\\._predict: Pr\\(satisfaction=3\\), predict\\(pmargin outcome\\(3\\)\\)")
  expect_manual_output_match(res, "4\\._predict: Pr\\(satisfaction=4\\), predict\\(pmargin outcome\\(4\\)\\)")
  expect_manual_output_match(res, "Unconditional")

  expect_manual_output_match(res, "1\\s+-\\s*\\.0234776\\s+\\.0019176\\s+-12\\.24\\s+0\\.000\\s+-\\s*\\.027236\\s+-\\s*\\.0197192")
  expect_manual_output_match(res, "2\\s+-\\s*\\.0230858\\s+\\.0015143\\s+-15\\.24\\s+0\\.000\\s+-\\s*\\.0260538\\s+-\\s*\\.0201178")
  expect_manual_output_match(res, "3\\s+-\\s*\\.0020603\\s+\\.001142\\s+-1\\.80\\s+0\\.071\\s+-\\s*\\.0042987\\s+\\.000178")
  expect_manual_output_match(res, "4\\s+\\.0486238\\s+\\.0018593\\s+26\\.15\\s+0\\.000\\s+\\.0449795\\s+\\.052268")
})

test_that("heckoprobit postestimation: R oracle validates satisfaction categories", {
  w <- as.data.frame(haven::read_dta(manual_data_path("womensat")))
  expect_equal(sum(!is.na(w$satisfaction[w$work == 1])), 3480)
  expect_setequal(sort(unique(w$satisfaction)), c(1, 2, 3, 4))
  expect_equal(mean(w$education[w$work == 1]) > 0, TRUE)
  expect_equal(all(w$age >= 18), TRUE)
})
