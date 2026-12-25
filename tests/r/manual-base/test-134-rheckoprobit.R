# Stata 19 Base Reference Manual — heckoprobit
# https://www.stata.com/manuals/rheckoprobit.pdf
#
# Example 1 fits an ordered probit selection model of job satisfaction on
# womensat.dta:
#   heckoprobit satisfaction education age,
#       select(work=education age i.married##c.children)

test_that("heckoprobit: manual example 1 ordered probit with sample selection", {
  res <- run_manual_example(
    c(
      'use "womensat.dta", clear',
      "heckoprobit satisfaction education age, select(work=education age i.married##c.children)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_LL=" e(ll)',
      'display "E_KCAT=" e(k_cat)'
    ),
    data = "womensat"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Ordered probit model with sample selection\\s+Number of obs\\s+=\\s+5,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+3,480")
  expect_manual_output_match(res, "Nonselected =\\s+1,520")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+842\\.42")
  expect_manual_output_match(res, "Log likelihood = -6083\\.037\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "satisfaction")
  expect_manual_output_match(res, "education\\s+\\.1536381\\s+\\.0068266\\s+22\\.51\\s+0\\.000\\s+\\.1402583\\s+\\.1670179")
  expect_manual_output_match(res, "age\\s+\\.0334463\\s+\\.0024049\\s+13\\.91\\s+0\\.000\\s+\\.0287329\\s+\\.0381598")

  expect_manual_output_match(res, "work")
  expect_manual_output_match(res, "education\\s+\\.0512494\\s+\\.0068095\\s+7\\.53\\s+0\\.000\\s+\\.037903\\s+\\.0645958")
  expect_manual_output_match(res, "age\\s+\\.0288084\\s+\\.0026528\\s+10\\.86\\s+0\\.000\\s+\\.023609\\s+\\.0340078")
  expect_manual_output_match(res, "1\\.married\\s+\\.6120876\\s+\\.0700055\\s+8\\.74\\s+0\\.000\\s+\\.4748794\\s+\\.7492958")
  expect_manual_output_match(res, "children\\s+\\.5140995\\s+\\.0288529\\s+17\\.82\\s+0\\.000\\s+\\.4575489\\s+\\.5706501")
  expect_manual_output_match(res, "1\\s+-\\s*\\.1337573\\s+\\.035126\\s+-3\\.81\\s+0\\.000\\s+-\\s*\\.202603\\s+-\\s*\\.0649117")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.203036\\s+\\.125772\\s+-17\\.52\\s+0\\.000\\s+-\\s*2\\.449545\\s+-\\s*1\\.956528")

  expect_manual_output_match(res, "/cut1\\s+1\\.728757\\s+\\.1232063\\s+14\\.03\\s+0\\.000\\s+1\\.487277\\s+1\\.970237")
  expect_manual_output_match(res, "/cut2\\s+2\\.64357\\s+\\.116586\\s+22\\.67\\s+0\\.000\\s+2\\.415066\\s+2\\.872075")
  expect_manual_output_match(res, "/cut3\\s+3\\.642911\\s+\\.1178174\\s+30\\.92\\s+0\\.000\\s+3\\.411993\\s+3\\.873829")
  expect_manual_output_match(res, "/athrho\\s+\\.7430919\\s+\\.0780998\\s+9\\.51\\s+0\\.000\\s+\\.5900191\\s+\\.8961646")
  expect_manual_output_match(res, "rho\\s+\\.6310096\\s+\\.0470026\\s+\\.5299093\\s+\\.7144252")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 88\\.10\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 5000)
  expect_equal(manual_num(res, "E_NSEL"), 3480)
  expect_equal(manual_num(res, "E_NNONSEL"), 1520)
  expect_equal(manual_num(res, "E_RHO"), 0.6310096, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LL"), -6083.037, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_KCAT"), 4)
})

test_that("heckoprobit: R oracle validates womensat selection counts and outcome levels", {
  w <- as.data.frame(haven::read_dta(manual_data_path("womensat")))
  expect_equal(dim(w), c(5000, 8))
  expect_equal(sum(w$work == 1), 3480)
  expect_equal(sum(w$work == 0), 1520)
  expect_setequal(sort(unique(na.omit(w$satisfaction))), c(1, 2, 3, 4))
  expect_true(all(table(w$satisfaction[w$work == 1]) > 0))
  expect_true(all(c("education", "age", "married", "children") %in% names(w)))
})
