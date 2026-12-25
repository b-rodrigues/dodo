# Analytical verification of Q-weights
#
# Uses toy datasets where Q-weights can be computed by hand,
# then compares against build_stack() output.
#
# Setup (both datasets):
#   4 units: state 1 (base pop=100), state 2 (200), state 3 (300), state 4 (400)
#   6 time periods: 2010-2015
#   State 1 adopts 2012, State 2 adopts 2014, States 3-4 never adopt
#   kappa_pre=1, kappa_post=1 -> event times {-1, 0, 1}
#   control_type = "both"
#
# Sub-experiments:
#   Sub-exp 2012: treated={1}, controls={2,3,4}  (state 2 adopts 2014 > 2013)
#   Sub-exp 2014: treated={2}, controls={3,4}    (state 1 already treated)
#
# Stack structure:
#   Sub-exp 2012: 1 treated + 3 controls x 3 event times = 12 rows
#   Sub-exp 2014: 1 treated + 2 controls x 3 event times = 9 rows
#   Total: 21 rows

library(data.table)

# ---- Helper functions ----

make_constant_pop_data <- function() {
  data.table(
    state = rep(1:4, each = 6),
    year = rep(2010:2015, 4),
    adopt_year = rep(c(2012, 2014, NA, NA), each = 6),
    outcome = rep(1:4, each = 6),
    population = rep(c(100, 200, 300, 400), each = 6)
  )
}

make_timevarying_pop_data <- function() {
  dt <- data.table(
    state = rep(1:4, each = 6),
    year = rep(2010:2015, 4),
    adopt_year = rep(c(2012, 2014, NA, NA), each = 6),
    outcome = rep(1:4, each = 6)
  )
  bases <- c(100, 200, 300, 400)
  dt[, population := bases[state] * (1 + 0.10 * (year - 2010))]
  dt
}


# ============================================================
# Test 1: unit_weights (formerly ATT weights)
# ============================================================
# stack_treat_n = 6, stack_control_n = 15
# sub_treat_n: both = 3 -> sub_numerator_share = 3/6 = 1/2 each
# sub_control_n: 2012 = 9, 2014 = 6
# sub_control_share: 2012 = 9/15 = 3/5, 2014 = 6/15 = 2/5
#
# Q(treated) = 1
# Q(controls, 2012) = (1/2) / (3/5) = 5/6
# Q(controls, 2014) = (1/2) / (2/5) = 5/4

test_that("unit_weights match hand computation", {
  dt <- make_constant_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       control_type = "both",
                       weight_type = "unit_weights")

  expect_equal(nrow(stack), 21L)

  # Treated: Q = 1
  expect_true(all(stack[treat == 1, q_weight] == 1.0))

  # Controls sub-exp 2012: Q = 5/6
  expect_equal(
    stack[treat == 0 & sub_exp == 2012, q_weight],
    rep(5/6, 9),
    tolerance = 1e-12
  )

  # Controls sub-exp 2014: Q = 5/4
  expect_equal(
    stack[treat == 0 & sub_exp == 2014, q_weight],
    rep(5/4, 6),
    tolerance = 1e-12
  )
})


# ============================================================
# Test 2: population_between weights
# ============================================================
# sub_treat_pop(2012) = 3 rows x pop 100 = 300
# sub_treat_pop(2014) = 3 rows x pop 200 = 600
# stack_treat_pop = 900
# sub_numerator_share: 2012 = 300/900 = 1/3, 2014 = 600/900 = 2/3
# sub_control_share: same as unit_weights (count-based) = 3/5, 2/5
#
# Q(treated) = 1
# Q(controls, 2012) = (1/3) / (3/5) = 5/9
# Q(controls, 2014) = (2/3) / (2/5) = 5/3

test_that("population_between weights match hand computation", {
  dt <- make_constant_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       weight_type = "population_between",
                       pop_var = "population")

  expect_true(all(stack[treat == 1, q_weight] == 1.0))

  expect_equal(
    stack[treat == 0 & sub_exp == 2012, q_weight],
    rep(5/9, 9),
    tolerance = 1e-12
  )

  expect_equal(
    stack[treat == 0 & sub_exp == 2014, q_weight],
    rep(5/3, 6),
    tolerance = 1e-12
  )
})


# ============================================================
# Test 3: pop_constant weights
# ============================================================
# Effective counts (treat x pop and (1-treat) x pop summed over all rows):
#   stack_eff_treat = 3x100 + 3x200 = 900
#   stack_eff_control:
#     2012: 3x200 + 3x300 + 3x400 = 2700
#     2014: 3x300 + 3x400 = 2100
#     total = 4800
#
# sub_eff_treat_share: 2012 = 300/900 = 1/3,  2014 = 600/900 = 2/3
# sub_eff_control_share: 2012 = 2700/4800 = 9/16, 2014 = 2100/4800 = 7/16
#
# Q_raw(controls, 2012) = (1/3) / (9/16) = 16/27
# Q_raw(controls, 2014) = (2/3) / (7/16) = 32/21
# Final = Q_raw x pop_var

test_that("pop_constant weights match hand computation", {
  dt <- make_constant_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       weight_type = "pop_constant",
                       pop_var = "population")

  # Treated: Q_raw = 1, final = 1 x pop
  expect_equal(stack[treat == 1 & state == 1, q_weight],
               rep(100, 3), tolerance = 1e-12)
  expect_equal(stack[treat == 1 & state == 2, q_weight],
               rep(200, 3), tolerance = 1e-12)

  # Controls sub-exp 2012: Q_raw = 16/27, final = (16/27) x pop
  expect_equal(stack[treat == 0 & state == 2 & sub_exp == 2012, q_weight],
               rep(16/27 * 200, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2012, q_weight],
               rep(16/27 * 300, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2012, q_weight],
               rep(16/27 * 400, 3), tolerance = 1e-10)

  # Controls sub-exp 2014: Q_raw = 32/21, final = (32/21) x pop
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2014, q_weight],
               rep(32/21 * 300, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2014, q_weight],
               rep(32/21 * 400, 3), tolerance = 1e-10)
})


# ============================================================
# Test 4: sample_share weights
# ============================================================
# sub_total_n: 2012 = 12, 2014 = 9; stack_total_n = 21
# sub_numerator_share: 2012 = 12/21 = 4/7, 2014 = 9/21 = 3/7
# sub_control_share: 2012 = 9/15 = 3/5, 2014 = 6/15 = 2/5
#
# Q(treated) = 1
# Q(controls, 2012) = (4/7) / (3/5) = 20/21
# Q(controls, 2014) = (3/7) / (2/5) = 15/14

test_that("sample_share weights match hand computation", {
  dt <- make_constant_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       weight_type = "sample_share")

  expect_true(all(stack[treat == 1, q_weight] == 1.0))

  expect_equal(
    stack[treat == 0 & sub_exp == 2012, q_weight],
    rep(20/21, 9),
    tolerance = 1e-12
  )

  expect_equal(
    stack[treat == 0 & sub_exp == 2014, q_weight],
    rep(15/14, 6),
    tolerance = 1e-12
  )
})


# ============================================================
# Test 5: pop_total_periods = pop_constant x n_event_times
#          when population is constant
# ============================================================
# With constant pop, pop_ti = n_event_times x pop_var, so
# pop_total_periods weight = pop_constant weight x n_event_times.

test_that("pop_total_periods = pop_constant * n_event_times when pop is constant", {
  dt <- make_constant_pop_data()

  stack_const <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 1, kappa_post = 1,
                              weight_type = "pop_constant",
                              pop_var = "population")

  stack_tp <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 1, kappa_post = 1,
                           weight_type = "pop_total_periods",
                           pop_var = "population")

  n_event_times <- 1 + 1 + 1  # kappa_pre + kappa_post + 1

  # Sort both to ensure row alignment
  setorder(stack_const, sub_exp, state, event_time)
  setorder(stack_tp, sub_exp, state, event_time)

  ratio <- stack_tp$q_weight / stack_const$q_weight
  expect_true(all(abs(ratio - n_event_times) < 1e-10))
})


# ============================================================
# Test 6: pop_constant errors with time-varying population
# ============================================================

test_that("pop_constant errors when population varies over time", {
  dt <- make_timevarying_pop_data()

  expect_error(
    build_stack(dt, "year", "state", "adopt_year",
                kappa_pre = 1, kappa_post = 1,
                weight_type = "pop_constant",
                pop_var = "population"),
    "varies over time within units.*pop_total_periods"
  )
})


# ============================================================
# Test 7: pop_total_periods with time-varying population
# ============================================================
# Population: base_s x (1 + 0.10 x (t - 2010))
#   State 1: 100, 110, 120, 130, 140, 150
#   State 2: 200, 220, 240, 260, 280, 300
#   State 3: 300, 330, 360, 390, 420, 450
#   State 4: 400, 440, 480, 520, 560, 600
#
# Sub-exp 2012 (years 2011-2013):
#   State 1 (treated): pop 110, 120, 130
#   State 2 (control): pop 220, 240, 260
#   State 3 (control): pop 330, 360, 390
#   State 4 (control): pop 440, 480, 520
#
# Sub-exp 2014 (years 2013-2015):
#   State 2 (treated): pop 260, 280, 300
#   State 3 (control): pop 390, 420, 450
#   State 4 (control): pop 520, 560, 600
#
# Effective counts (using pop_var, not pop_ti):
#   stack_eff_treat = 360 + 840 = 1200
#   stack_eff_control = 3240 + 2940 = 6180
#   sub_eff_treat: 2012 = 360, 2014 = 840
#   sub_eff_control: 2012 = 3240, 2014 = 2940
#
# Shares:
#   sub_eff_treat_share: 2012 = 360/1200 = 3/10, 2014 = 840/1200 = 7/10
#   sub_eff_control_share: 2012 = 3240/6180 = 54/103, 2014 = 2940/6180 = 49/103
#
# Q_raw(controls, 2012) = (3/10) / (54/103) = 103/180
# Q_raw(controls, 2014) = (7/10) / (49/103) = 103/70
#
# pop_ti (sum of pop over event-time window per unit-sub_exp):
#   State 1, 2012: 110+120+130 = 360
#   State 2, 2012: 220+240+260 = 720
#   State 3, 2012: 330+360+390 = 1080
#   State 4, 2012: 440+480+520 = 1440
#   State 2, 2014: 260+280+300 = 840
#   State 3, 2014: 390+420+450 = 1260
#   State 4, 2014: 520+560+600 = 1680
#
# Final = Q_raw x pop_ti:
#   Treated:
#     State 1, 2012: 1 x 360 = 360
#     State 2, 2014: 1 x 840 = 840
#   Controls:
#     State 2, 2012: (103/180) x 720 = 103 x 4 = 412
#     State 3, 2012: (103/180) x 1080 = 103 x 6 = 618
#     State 4, 2012: (103/180) x 1440 = 103 x 8 = 824
#     State 3, 2014: (103/70) x 1260 = 103 x 18 = 1854
#     State 4, 2014: (103/70) x 1680 = 103 x 24 = 2472

test_that("pop_total_periods matches hand computation with time-varying pop", {
  dt <- make_timevarying_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       weight_type = "pop_total_periods",
                       pop_var = "population")

  # Treated
  expect_equal(stack[treat == 1 & state == 1, q_weight],
               rep(360, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 1 & state == 2, q_weight],
               rep(840, 3), tolerance = 1e-10)

  # Controls sub-exp 2012
  expect_equal(stack[treat == 0 & state == 2 & sub_exp == 2012, q_weight],
               rep(412, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2012, q_weight],
               rep(618, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2012, q_weight],
               rep(824, 3), tolerance = 1e-10)

  # Controls sub-exp 2014
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2014, q_weight],
               rep(1854, 3), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2014, q_weight],
               rep(2472, 3), tolerance = 1e-10)

  # Key property: weights are constant within (state, sub_exp)
  weight_variation <- stack[, .(n_unique = uniqueN(q_weight)),
                            by = .(state, sub_exp)]
  expect_true(all(weight_variation$n_unique == 1L))
})


# ============================================================
# Test 8: Verify sub-experiment structure
# ============================================================
# Confirm the expected units appear in each sub-experiment.

test_that("sub-experiment composition matches expectations", {
  dt <- make_constant_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       control_type = "both",
                       weight_type = "unit_weights")

  # Two sub-experiments
  expect_equal(sort(unique(stack$sub_exp)), c(2012, 2014))

  # Sub-exp 2012: treated = {1}, controls = {2, 3, 4}
  expect_equal(sort(unique(stack[sub_exp == 2012 & treat == 1, state])), 1L)
  expect_equal(sort(unique(stack[sub_exp == 2012 & treat == 0, state])), 2:4)

  # Sub-exp 2014: treated = {2}, controls = {3, 4}
  expect_equal(sort(unique(stack[sub_exp == 2014 & treat == 1, state])), 2L)
  expect_equal(sort(unique(stack[sub_exp == 2014 & treat == 0, state])), 3:4)

  # Event times: {-1, 0, 1}
  expect_equal(sort(unique(stack$event_time)), -1:1)
})


# ============================================================
# Test 9: pop_period_specific with constant population
# ============================================================
# When population is constant, pop_period_specific = pop_constant exactly.

test_that("pop_period_specific matches pop_constant when pop is constant", {
  dt <- make_constant_pop_data()

  stack_const <- build_stack(dt, "year", "state", "adopt_year",
                              kappa_pre = 1, kappa_post = 1,
                              weight_type = "pop_constant",
                              pop_var = "population")

  stack_ps <- build_stack(dt, "year", "state", "adopt_year",
                           kappa_pre = 1, kappa_post = 1,
                           weight_type = "pop_period_specific",
                           pop_var = "population")

  setorder(stack_const, sub_exp, state, event_time)
  setorder(stack_ps, sub_exp, state, event_time)

  expect_equal(stack_ps$q_weight, stack_const$q_weight, tolerance = 1e-12)
})


# ============================================================
# Test 10: pop_period_specific with time-varying population
# ============================================================
# Uses the same Q_raw as pop_total_periods (effective shares are identical),
# but final = Q_raw x p_sae (period-specific) instead of Q_raw x pop_ti.
#
# Q_raw(controls, 2012) = 103/180
# Q_raw(controls, 2014) = 103/70
#
# Final = Q_raw x pop_sae:
#   Treated (Q_raw = 1):
#     State 1, 2012, e=-1,0,1: pop = 110, 120, 130
#     State 2, 2014, e=-1,0,1: pop = 260, 280, 300
#   Controls sub-exp 2012 (Q_raw = 103/180):
#     State 2, e=-1,0,1: (103/180)*220, (103/180)*240, (103/180)*260
#     State 3, e=-1,0,1: (103/180)*330, (103/180)*360, (103/180)*390
#     State 4, e=-1,0,1: (103/180)*440, (103/180)*480, (103/180)*520
#   Controls sub-exp 2014 (Q_raw = 103/70):
#     State 3, e=-1,0,1: (103/70)*390, (103/70)*420, (103/70)*450
#     State 4, e=-1,0,1: (103/70)*520, (103/70)*560, (103/70)*600

test_that("pop_period_specific matches hand computation with time-varying pop", {
  dt <- make_timevarying_pop_data()
  stack <- build_stack(dt, "year", "state", "adopt_year",
                       kappa_pre = 1, kappa_post = 1,
                       weight_type = "pop_period_specific",
                       pop_var = "population")

  setorder(stack, sub_exp, state, event_time)

  # Treated: Q_raw = 1, final = pop_sae
  expect_equal(stack[treat == 1 & state == 1, q_weight],
               c(110, 120, 130), tolerance = 1e-10)
  expect_equal(stack[treat == 1 & state == 2, q_weight],
               c(260, 280, 300), tolerance = 1e-10)

  # Controls sub-exp 2012: Q_raw = 103/180
  q_raw_2012 <- 103/180
  expect_equal(stack[treat == 0 & state == 2 & sub_exp == 2012, q_weight],
               q_raw_2012 * c(220, 240, 260), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2012, q_weight],
               q_raw_2012 * c(330, 360, 390), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2012, q_weight],
               q_raw_2012 * c(440, 480, 520), tolerance = 1e-10)

  # Controls sub-exp 2014: Q_raw = 103/70
  q_raw_2014 <- 103/70
  expect_equal(stack[treat == 0 & state == 3 & sub_exp == 2014, q_weight],
               q_raw_2014 * c(390, 420, 450), tolerance = 1e-10)
  expect_equal(stack[treat == 0 & state == 4 & sub_exp == 2014, q_weight],
               q_raw_2014 * c(520, 560, 600), tolerance = 1e-10)

  # Key property: weights DO vary across event times
  weight_variation <- stack[, .(n_unique = uniqueN(q_weight)),
                            by = .(state, sub_exp)]
  expect_true(all(weight_variation$n_unique > 1L))
})
