# Manual entry: https://www.stata.com/manuals/miworkflow.pdf
# End-to-end worked example from [MI] Workflow (Stata 19)

test_that("mi workflow: end-to-end mheart5 example across styles", {
  res <- run_manual_example(c(
    "use mheart5, clear",
    "mi set flong",
    "mi describe",
    "mi misstable summarize",
    "mi misstable nested",
    "mi register imputed age bmi",
    "set seed 20039",
    "mi impute monotone (regress) age bmi = attack smokes hsgrad female, add(20)",
    "mi describe, detail",
    "mi convert mlong",
    "mi query",
    "display \"ST1=\" r(style)",
    "mi convert wide, clear",
    "mi query",
    "display \"ST2=\" r(style)",
    "mi estimate: logit attack smokes age bmi hsgrad female",
    "display \"M=\" e(M_mi)",
    "mi estimate, or"
  ), data = "mheart5")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Style:\\s+flong")
  expect_manual_output_match(res, "age\\(12; 20\\*0\\)")
  expect_manual_output_match(res, "bmi\\(28; 20\\*0\\)")
  expect_equal(manual_tag(res, "ST1"), "mlong")
  expect_equal(manual_tag(res, "ST2"), "wide")
  expect_manual_num_approx(res, "M", 20, tol = 0)
  expect_manual_output_match(res, "Odds ratio")
})
