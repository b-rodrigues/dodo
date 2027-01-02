# Manual entry: https://www.stata.com/manuals/mimiimputeusermethod.pdf
# Worked example (naivereg) from [MI] mi impute usermethod (Stata 19)

test_that("mi impute usermethod: naivereg parser/init/imputer on auto", {
  res <- run_manual_example(c(
    "program define mi_impute_cmd_naivereg_parse",
    "  syntax anything [if] [, *]",
    "  gettoken ivar xvars : anything",
    "  u_mi_impute_user_setup `if', ivars(`ivar') xvars(`xvars')",
    "end",
    "program define mi_impute_cmd_naivereg_init",
    "  quietly regress $MI_IMPUTE_user_ivar $MI_IMPUTE_user_xvars if $MI_IMPUTE_user_touse",
    "end",
    "program define mi_impute_cmd_naivereg",
    "  quietly replace $MI_IMPUTE_user_ivar = 3 if $MI_IMPUTE_user_miss==1",
    "end",
    "use auto, clear",
    "mi set wide",
    "mi register imputed rep78",
    "mi impute naivereg rep78 mpg weight, add(2)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_user.dta, replace"
  ), data = "auto")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "User method naivereg")
  expect_manual_row_approx(res, "^\\s*rep78\\s*\\|", c(69, 5, 5, 74), tol = 0)
  expect_manual_num_approx(res, "M", 2, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "usermethod")
  expect_equal(manual_tag(res, "IVARS"), "rep78")

  d <- read_dta(file.path(res$workdir, "out_user.dta"))
  miss_idx <- is.na(d$rep78)
  expect_equal(sum(miss_idx), 5L)
  expect_true(all(d$`_1_rep78`[miss_idx] == 3))
  expect_true(all(d$`_2_rep78`[miss_idx] == 3))
})
