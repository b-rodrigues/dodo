# Design-screen (D) option of kappa_trade_offs(): definitions, backward
# compatibility, weight-type masses, balancing, and duck equivalence.

make_screen_panel <- function() {
  set.seed(42)
  big <- data.table::CJ(unit = 1:400, year = 1:30)
  ad <- data.table::data.table(
    unit = 1:400,
    adopt_year = sample(c(NA, 8, 8, 8, 12, 20, 25), 400, replace = TRUE)
  )
  big <- merge(big, ad, by = "unit")
  big[, pop := 1000 + unit * 7 + year]
  big[!(unit %% 13 == 0 & year %% 4 == 0)]  # holes -> unbalanced panel
}

test_that("screen = FALSE output is unchanged (backward compatibility)", {
  data(medicaid)
  t0 <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                         kappa_pre_range = 2:3, kappa_post_range = 2:3)
  t1 <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                         kappa_pre_range = 2:3, kappa_post_range = 2:3,
                         screen = TRUE)
  expect_false("D" %in% names(t0))
  expect_null(attr(t0, "cohort_weights"))
  sub <- as.data.frame(t1[, names(t0), with = FALSE])
  attr(sub, "cohort_weights") <- NULL
  expect_equal(sub, as.data.frame(t0))
})

test_that("D matches a direct computation from build_stack unit counts", {
  data(medicaid)
  to <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                         kappa_pre_range = 2, kappa_post_range = 2,
                         control_type = "both", screen = TRUE)
  st <- build_stack(medicaid, "year", "state", "adopt_year",
                    kappa_pre = 2, kappa_post = 2, control_type = "both")
  cnt <- unique(st[, .(state, sub_exp, treat)])[
    , .(nD = as.numeric(sum(treat == 1)), nC = as.numeric(sum(treat == 0))),
    by = sub_exp]
  cnt <- cnt[nD > 0 & nC > 0]
  cnt[, wT := nD / sum(nD)]
  cnt[, S := nD * nC / (nD + nC)]
  cnt[, wS := S / sum(S)]
  expect_equal(to$D, cnt[, sum(abs(wS - wT))], tolerance = 1e-12)
  cw <- attr(to, "cohort_weights")
  expect_equal(cw[order(focal), w_target], cnt[order(sub_exp), wT],
               tolerance = 1e-12)
  expect_equal(cw[order(focal), w_precision], cnt[order(sub_exp), wS],
               tolerance = 1e-12)
})

test_that("population masses change D and match build_stack pop sums", {
  dt <- make_screen_panel()
  to_u <- kappa_trade_offs(dt, "year", "unit", "adopt_year",
                           kappa_pre_range = 2, kappa_post_range = 2,
                           screen = TRUE)
  to_p <- kappa_trade_offs(dt, "year", "unit", "adopt_year",
                           kappa_pre_range = 2, kappa_post_range = 2,
                           screen = TRUE, weight_type = "pop_total_periods",
                           pop_var = "pop")
  expect_false(isTRUE(all.equal(to_u$D, to_p$D)))
  st <- build_stack(dt, "year", "unit", "adopt_year",
                    kappa_pre = 2, kappa_post = 2, control_type = "both")
  m <- st[, .(mD = sum(as.numeric(pop[treat == 1])),
              mC = sum(as.numeric(pop[treat == 0]))), by = sub_exp]
  m[, wT := mD / sum(mD)][, S := mD * mC / (mD + mC)][, wS := S / sum(S)]
  expect_equal(to_p$D, m[, sum(abs(wS - wT))], tolerance = 1e-10)
})

test_that("complete_window balancing restricts to fully observed units", {
  dt <- make_screen_panel()
  to_a <- kappa_trade_offs(dt, "year", "unit", "adopt_year",
                           kappa_pre_range = 2, kappa_post_range = 2,
                           screen = TRUE, balance = "as_is")
  to_b <- kappa_trade_offs(dt, "year", "unit", "adopt_year",
                           kappa_pre_range = 2, kappa_post_range = 2,
                           screen = TRUE, balance = "complete_window")
  cwa <- attr(to_a, "cohort_weights")
  cwb <- attr(to_b, "cohort_weights")
  expect_true(all(cwb$m_treated <= cwa$m_treated))
  expect_true(all(cwb$m_control <= cwa$m_control))
  # hand check for one cohort: units present at all 5 event times
  focal0 <- cwb$focal[1]
  win <- dt[year >= focal0 - 2 & year <= focal0 + 2 & adopt_year == focal0]
  full <- win[, .N, by = unit][N == 5, .N]
  expect_equal(cwb[focal == focal0, m_treated], as.numeric(full))
})

test_that("screen argument validation errors are informative", {
  data(medicaid)
  expect_error(
    kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                     screen = TRUE, weight_type = "pop_total_periods"),
    "requires pop_var"
  )
  expect_error(
    kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                     screen = TRUE, weight_type = "sample_share",
                     weight_var = "anything"),
    "weight_var"
  )
})

test_that("duck screen equals in-memory screen across weight types", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  dt <- make_screen_panel()
  specs <- list(
    list(weight_type = "unit_weights", pop_var = NULL, balance = "as_is"),
    list(weight_type = "sample_share", pop_var = NULL, balance = "as_is"),
    list(weight_type = "pop_constant", pop_var = "pop", balance = "as_is"),
    list(weight_type = "pop_total_periods", pop_var = "pop",
         balance = "as_is"),
    list(weight_type = "pop_total_periods", pop_var = "pop",
         balance = "complete_window")
  )
  for (sp in specs) {
    # pop_constant needs a unit-constant column
    d2 <- data.table::copy(dt)
    if (identical(sp$weight_type, "pop_constant")) {
      d2[, pop := 1000 + unit * 7]
    }
    tm <- kappa_trade_offs(d2, "year", "unit", "adopt_year",
                           kappa_pre_range = 1:3, kappa_post_range = 1:3,
                           screen = TRUE, weight_type = sp$weight_type,
                           pop_var = sp$pop_var, balance = sp$balance)
    td <- kappa_trade_offs(d2, "year", "unit", "adopt_year",
                           kappa_pre_range = 1:3, kappa_post_range = 1:3,
                           screen = TRUE, weight_type = sp$weight_type,
                           pop_var = sp$pop_var, balance = sp$balance,
                           duck = TRUE)
    expect_equal(as.data.frame(tm), as.data.frame(td), tolerance = 1e-10,
                 info = paste(sp$weight_type, sp$balance))
    cwm <- attr(tm, "cohort_weights")[order(kappa_pre, kappa_post, focal)]
    cwd <- attr(td, "cohort_weights")[order(kappa_pre, kappa_post, focal)]
    expect_equal(cwm$m_treated, cwd$m_treated, tolerance = 1e-10)
    expect_equal(cwm$m_control, cwd$m_control, tolerance = 1e-10)
  }
})

test_that("survey weight_var masses equal window weight sums", {
  dt <- make_screen_panel()
  dt[, svy_w := 1 + (unit %% 5) / 10]
  to <- kappa_trade_offs(dt, "year", "unit", "adopt_year",
                         kappa_pre_range = 2, kappa_post_range = 2,
                         screen = TRUE, weight_var = "svy_w")
  cw <- attr(to, "cohort_weights")
  focal0 <- cw$focal[1]
  win <- dt[year >= focal0 - 2 & year <= focal0 + 2 & adopt_year == focal0]
  expect_equal(cw[focal == focal0, m_treated], win[, sum(svy_w)],
               tolerance = 1e-10)
})
