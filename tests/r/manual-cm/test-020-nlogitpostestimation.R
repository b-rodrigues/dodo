# Stata 19 Choice Models Reference Manual — nlogit postestimation
# https://www.stata.com/manuals/cmnlogitpostestimation.pdf

test_that("CM manual 020 nlogit postestimation: estat alternatives, predict p*, condp, xb*, iv", {
  res <- run_manual_example(
    c(
      'use "restaurant.dta", clear',
      "nlogitgen type = restaurant(fast: Freebirds | MamasPizza, family: CafeEccell | LosNortenos | WingsNmore, fancy: Christophers | MadCows)",
      "quietly nlogit chosen cost rating distance || type: income kids, base(family) || restaurant:, noconst case(family_id)",
      'display "ESTAT_ALT"',
      "estat alternatives",
      'display "PRED_P"',
      "predict p*",
      "predict condp, condp hlevel(2)",
      "sort family_id type restaurant",
      "list restaurant type chosen p2 p1 condp in 1/14, sepby(family_id) divider",
      'display "PRED_XB_IV"',
      "predict xb*, xb",
      "predict iv, iv",
      "list restaurant type chosen xb* iv in 1/14, sepby(family_id) divider"
    ),
    data = "restaurant"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sa <- manual_section(res, "ESTAT_ALT", "PRED_P")
  expect_manual_output_match(sa, "Alternatives summary for type")
  expect_manual_row_approx(sa, "^\\s*1\\s+1\\s+fast\\s+", c(600, 27, 9.00), tol = 0.01)
  expect_manual_row_approx(sa, "^\\s*2\\s+2\\s+family\\s+", c(900, 222, 74.00), tol = 0.01)
  expect_manual_row_approx(sa, "^\\s*3\\s+3\\s+fancy\\s+", c(600, 51, 17.00), tol = 0.01)
  expect_manual_output_match(sa, "Alternatives summary for restaurant")
  expect_manual_row_approx(sa, "^\\s*1\\s+1\\s+Freebirds\\s+", c(300, 12, 4.00), tol = 0.01)
  expect_manual_row_approx(sa, "^\\s*3\\s+3\\s+CafeEccell\\s+", c(300, 78, 26.00), tol = 0.01)
  expect_manual_row_approx(sa, "^\\s*7\\s+7\\s+MadCows\\s+", c(300, 24, 8.00), tol = 0.01)

  sp <- manual_section(res, "PRED_P", "PRED_XB_IV")
  expect_manual_row_approx(sp, "^\\s*1\\.\\s+Freebirds\\s+fast\\s+1\\s+", c(0.0642332, 0.1189609, 0.5399519), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*2\\.\\s+MamasPizza\\s+fast\\s+0\\s+", c(0.0547278, 0.1189609, 0.4600481), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*3\\.\\s+CafeEccell\\s+family\\s+0\\s+", c(0.284409, 0.7738761, 0.3675124), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*4\\.\\s+LosNortenos\\s+family\\s+0\\s+", c(0.3045242, 0.7738761, 0.3935051), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*5\\.\\s+WingsNmore\\s+family\\s+0\\s+", c(0.1849429, 0.7738761, 0.2389825), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*6\\.\\s+Christophers\\s+fancy\\s+0\\s+", c(0.0429508, 0.107163, 0.4007991), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*7\\.\\s+MadCows\\s+fancy\\s+0\\s+", c(0.0642122, 0.107163, 0.5992009), tol = 1e-3)
  expect_manual_row_approx(sp, "^\\s*14\\.\\s+MadCows\\s+fancy\\s+0\\s+", c(0.0909125, 0.1950402, 0.466122), tol = 1e-3)

  sx <- manual_section(res, "PRED_XB_IV")
  expect_manual_row_approx(sx, "^\\s*1\\.\\s+Freebirds\\s+fast\\s+1\\s+", c(-1.124805, -1.476914, -0.2459659), tol = 5e-3)
  expect_manual_row_approx(sx, "^\\s*3\\.\\s+CafeEccell\\s+family\\s+0\\s+", c(0, -2.181112, 0.1303341), tol = 5e-3)
  expect_manual_row_approx(sx, "^\\s*6\\.\\s+Christophers\\s+fancy\\s+0\\s+", c(1.405185, -6.804211, -0.745332), tol = 5e-3)
  expect_manual_row_approx(sx, "^\\s*14\\.\\s+MadCows\\s+fancy\\s+0\\s+", c(1.490775, -5.915751, -0.6796131), tol = 5e-3)
})
