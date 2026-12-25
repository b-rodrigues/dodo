# duck = TRUE must reproduce kappa_trade_offs() exactly

test_that("duck kappa_trade_offs matches in-memory on medicaid (all control types)", {
  skip_if_no_duck()
  data(medicaid)

  for (ct in c("both", "never_treated", "not_yet_treated")) {
    mem <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                            kappa_pre_range = 0:3, kappa_post_range = 0:3,
                            control_type = ct)
    duck <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                             kappa_pre_range = 0:3, kappa_post_range = 0:3,
                             control_type = ct, duck = TRUE)
    expect_equal(as.data.frame(duck), as.data.frame(mem), info = ct)
  }
})

test_that("duck kappa_trade_offs matches in-memory with nyt_horizon", {
  skip_if_no_duck()
  data(medicaid)

  for (ct in c("both", "not_yet_treated")) {
    mem <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                            kappa_pre_range = 1:3, kappa_post_range = 1:3,
                            control_type = ct, nyt_horizon = 2L)
    duck <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                             kappa_pre_range = 1:3, kappa_post_range = 1:3,
                             control_type = ct, nyt_horizon = 2L, duck = TRUE)
    expect_equal(as.data.frame(duck), as.data.frame(mem), info = ct)
  }
})

test_that("duck kappa_trade_offs matches in-memory on smoke (Date variables)", {
  skip_if_no_duck()
  data(smoke)

  mem <- kappa_trade_offs(smoke, "date", "fips", "first_smoke_day",
                          kappa_pre_range = 0:2, kappa_post_range = 0:4)
  duck <- kappa_trade_offs(smoke, "date", "fips", "first_smoke_day",
                           kappa_pre_range = 0:2, kappa_post_range = 0:4,
                           duck = TRUE)
  expect_equal(as.data.frame(duck), as.data.frame(mem))
})

test_that("duck kappa_trade_offs handles infeasible kappa combinations", {
  skip_if_no_duck()
  data(medicaid)

  # kappa values so large no cohort is feasible -> zero rows must match
  mem <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                          kappa_pre_range = c(2L, 50L),
                          kappa_post_range = c(2L, 50L))
  duck <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                           kappa_pre_range = c(2L, 50L),
                           kappa_post_range = c(2L, 50L), duck = TRUE)
  expect_equal(as.data.frame(duck), as.data.frame(mem))
  expect_identical(duck[kappa_pre == 50L & kappa_post == 50L, n_sub_exp], 0L)
})
