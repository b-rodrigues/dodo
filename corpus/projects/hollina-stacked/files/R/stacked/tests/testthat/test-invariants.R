# Property-style invariants
#
# These encode relationships that must hold for ANY backend that claims to
# implement the stacked DiD pipeline (in-memory today, duck = TRUE later).
# The duck equivalence tests reuse the same scenarios via helper-backends.R.

test_that("invariant: kappa_trade_offs agrees with build_stack across the grid", {
  data(medicaid)

  for (ct in c("both", "never_treated", "not_yet_treated")) {
    kt <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                           kappa_pre_range = 1:3, kappa_post_range = 1:3,
                           control_type = ct)
    for (i in seq_len(nrow(kt))) {
      row <- kt[i]
      if (row$n_sub_exp == 0L) next
      stack <- suppressWarnings(
        build_stack(medicaid, "year", "state", "adopt_year",
                    kappa_pre = row$kappa_pre,
                    kappa_post = row$kappa_post,
                    control_type = ct))
      info <- sprintf("control_type=%s kp=%d kq=%d",
                      ct, row$kappa_pre, row$kappa_post)
      expect_identical(row$n_obs, nrow(stack), info = info)
      expect_identical(row$total_treated_obs, stack[treat == 1, .N], info = info)
      expect_identical(row$total_control_obs, stack[treat == 0, .N], info = info)
      expect_identical(row$n_sub_exp,
                       data.table::uniqueN(stack$sub_exp), info = info)
      expect_identical(row$n_event_times,
                       data.table::uniqueN(stack$event_time), info = info)
    }
  }
})

test_that("invariant: q-weight identities hold (unit_weights, panel)", {
  for (sc in backend_scenarios()) {
    stack <- build_scenario_stack(sc)
    info <- sc$outcome_var

    # Treated rows carry weight exactly 1
    expect_true(all(stack[treat == 1, q_weight] == 1), info = info)
    # Control weights are strictly positive and finite
    expect_true(all(is.finite(stack$q_weight) & stack$q_weight > 0), info = info)

    # Control weights are constant within sub-experiment and equal
    # (sub treated share) / (sub control share). A sub-experiment can have
    # zero controls (e.g. not_yet_treated at small kappas), so the identity
    # is asserted over sub-experiments that have controls.
    tt <- stack[treat == 1, .N]
    cc <- stack[treat == 0, .N]
    per_sub <- stack[, .(t_n = sum(treat), c_n = sum(1L - treat),
                         w = unique(q_weight[treat == 0])), by = sub_exp]
    with_controls <- per_sub[c_n > 0]
    expect_equal(with_controls$w,
                 (with_controls$t_n / tt) / (with_controls$c_n / cc),
                 tolerance = 1e-12, info = info)

    # Summing control weights over the stack recovers total control rows,
    # scaled by the treated share of sub-experiments that have controls
    expect_equal(sum(stack[treat == 0, q_weight]),
                 cc * sum(with_controls$t_n) / tt,
                 tolerance = 1e-8, info = info)
  }
})

test_that("invariant: stack_coefs has zero reference period and avg_post_att is the post-coef mean", {
  skip_if_not_installed("fixest")
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 3, kappa_post = 2)
  model <- stackreg(stack, "uninsured", cluster_var = "state", ref_period = -1L)
  coefs <- stack_coefs(model)

  ref_row <- coefs[event_time == -1L]
  expect_identical(nrow(ref_row), 1L)
  expect_identical(ref_row$estimate, 0)

  att <- attr(model, "avg_post_att")
  post_mean <- coefs[event_time >= 0, mean(estimate)]
  expect_equal(att$estimate, post_mean, tolerance = 1e-10)
  expect_equal(att$n_periods, coefs[event_time >= 0, .N])
})

test_that("invariant: fixest and lm backends give identical point estimates", {
  skip_if_not_installed("fixest")

  for (sc in backend_scenarios()) {
    stack <- build_scenario_stack(sc)
    m_fixest <- stacked:::.stackreg_fixest(stack, sc$outcome_var,
                                            cluster_var = NULL,
                                            ref_period = -1L,
                                            covariates = NULL)
    m_lm <- stacked:::.stackreg_lm(stack, sc$outcome_var,
                                    ref_period = -1L, covariates = NULL)
    attr(m_fixest, "avg_post_att") <-
      stacked:::.compute_avg_post_att(m_fixest, -1L)
    attr(m_lm, "avg_post_att") <-
      stacked:::.compute_avg_post_att(m_lm, -1L)
    expect_stack_models_equal(m_fixest, m_lm, tolerance = 1e-8)
  }
})

test_that("invariant: rcs q-weights sum to treated totals within sub_exp x event_time", {
  data(acs_micro)

  stack <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                       kappa_pre = 2, kappa_post = 1,
                       data_type = "repeated_cross_section")

  # RCS weights rescale each sub_exp x event_time cell by
  # (sub numerator share) / (cell share of the stack event-time count), so
  # summing weights within an event time recovers the raw stack-level counts:
  # sum over sub_exp of n(s,e) * share(s) / (n(s,e)/N(e)) = N(e).
  by_et <- stack[, .(w_treat = sum(q_weight[treat == 1]),
                     n_treat = sum(treat),
                     w_control = sum(q_weight[treat == 0]),
                     n_control = sum(1L - treat)), by = event_time]
  expect_equal(by_et$w_treat, as.numeric(by_et$n_treat), tolerance = 1e-8)
  expect_equal(by_et$w_control, as.numeric(by_et$n_control), tolerance = 1e-8)
})
