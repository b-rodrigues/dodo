# Stata 19 Survey Data Reference Manual — svy: tabulate oneway
# https://www.stata.com/manuals/svysvytabulateoneway.pdf
#
# Examples 1-2: One-way table on nhanes2b race, count ci deff deft,
# collect integration + collect export table1.pdf, plus verified R oracles.

test_that("svytabulateoneway manual 019: examples 1-2 on nhanes2b", {
  res <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      'display "EX1A"',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svy: tabulate race",
      'display "EX1A_R=" e(r)',
      'display "EX1A_N=" e(N)',
      'display "EX1A_POP=" %16.2f e(N_pop)',
      'display "EX1A_DF=" e(df_r)',
      'display "EX1B"',
      "svy: tabulate race, format(%11.3g) count ci deff deft",
      'display "EX2"',
      "svy: tabulate race, format(%11.3g) count ci deff deft collect",
      "collect dir",
      "collect label list result",
      "collect label list race",
      "collect layout",
      'collect export "table1.pdf", replace'
    ),
    data = "nhanes2b"
  )
  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1B")
  expect_manual_num_approx(e1a, "EX1A_R", 3, tol = 0)
  expect_manual_num_approx(e1a, "EX1A_N", 10351, tol = 0)
  expect_manual_num_approx(e1a, "EX1A_POP", 117157513, tol = 5)
  expect_manual_num_approx(e1a, "EX1A_DF", 31, tol = 0)
  expect_manual_row_approx(e1a, "^\\s*White\\s+", c(0.8792), tol = 1e-3)
  expect_manual_row_approx(e1a, "^\\s*Black\\s+", c(0.0955), tol = 1e-3)
  expect_manual_row_approx(e1a, "^\\s*Other\\s+", c(0.0253), tol = 1e-3)

  e1b <- manual_section(res, "EX1B", "EX2")
  expect_manual_row_approx(e1b, "^\\s*White\\s+", c(102999549, 97060400, 108938698, 60.2, 7.76), tol = 10, rel_tol = 1e-2)
  expect_manual_row_approx(e1b, "^\\s*Black\\s+", c(11189236, 8213964, 14164508, 18.6, 4.31), tol = 10, rel_tol = 1e-2)
  expect_manual_row_approx(e1b, "^\\s*Other\\s+", c(2968728, 414930, 5522526, 47.9, 6.92), tol = 10, rel_tol = 1e-2)

  e2 <- manual_section(res, "EX2")
  expect_manual_output_match(e2, "Tabulate")
  expect_manual_output_match(e2, "table1\\.pdf")
  expect_true(file.exists(file.path(res$workdir, "table1.pdf")))
})

test_that("svytabulateoneway manual 019: R survey oracle for race proportions and counts", {
  db <- load_svy_dta("nhanes2b")
  des <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~finalwgt, data = db, nest = TRUE)
  rt <- survey::svytotal(~factor(race), des, deff = "replace")
  rp <- survey::svymean(~factor(race), des, deff = "replace")

  res <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      "svy: tabulate race, count deff deft",
      "matrix P = e(Prop)",
      "matrix D = e(Deff)",
      'display "P1=" %16.10g el(P,1,1)',
      'display "P2=" %16.10g el(P,2,1)',
      'display "P3=" %16.10g el(P,3,1)',
      'display "D1=" %16.10g el(D,1,1)',
      'display "D2=" %16.10g el(D,1,2)',
      'display "D3=" %16.10g el(D,1,3)'
    ),
    data = "nhanes2b"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "P1", as.numeric(coef(rp)[1]), tol = 1e-5)
  expect_manual_num_approx(res, "P2", as.numeric(coef(rp)[2]), tol = 1e-5)
  expect_manual_num_approx(res, "P3", as.numeric(coef(rp)[3]), tol = 1e-5)
  expect_manual_num_approx(res, "D1", as.numeric(survey::deff(rt)[1]), tol = 1e-1)
  expect_manual_num_approx(res, "D2", as.numeric(survey::deff(rt)[2]), tol = 1e-1)
  expect_manual_num_approx(res, "D3", as.numeric(survey::deff(rt)[3]), tol = 1e-1)
})
