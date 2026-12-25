# stackreg model = "att" and fe = "interacted" options

test_that("att + interacted FEs reproduces the applied-example golden (smoke)", {
  skip_if_not_installed("fixest")
  data(smoke)

  stack <- build_stack(smoke, "date", "fips", "first_smoke_day",
                       kappa_pre = 2, kappa_post = 4,
                       control_type = "never_treated")
  m <- stackreg(stack, "dietal_pm25", cluster_var = "fips",
                model = "att", fe = "interacted",
                unit_var = "fips", time_var = "date")
  att <- attr(m, "avg_post_att")
  # same numbers as the manual feols(dep ~ treat:post | fips^sub_exp +
  # date^sub_exp) golden in test-golden-vignettes.R
  expect_equal(att$estimate, 1.704733575, tolerance = 1e-6)
  expect_equal(att$se, 0.1082881071, tolerance = 1e-6)
  expect_true(is.na(att$n_periods))
})

test_that("signflip: att recovers +2.4 under both fe options; event study interacted matches", {
  skip_if_not_installed("fixest")
  data(signflip)

  stack <- build_stack(signflip, "year", "id", "adopt_year",
                       kappa_pre = 2, kappa_post = 1)

  m_sat <- stackreg(stack, "outcome", cluster_var = "id", model = "att")
  expect_equal(attr(m_sat, "avg_post_att")$estimate, 2.4, tolerance = 1e-10)

  m_int <- stackreg(stack, "outcome", cluster_var = "id", model = "att",
                    fe = "interacted", unit_var = "id", time_var = "year")
  expect_equal(attr(m_int, "avg_post_att")$estimate, 2.4, tolerance = 1e-10)

  # event study with interacted FEs: post coefficients all +2.4, pre = 0;
  # stack_coefs must parse the i(event_time, treat) coefficient names
  es_int <- stackreg(stack, "outcome", cluster_var = "id",
                     model = "event_study", fe = "interacted",
                     unit_var = "id", time_var = "year")
  cf <- stack_coefs(es_int)
  expect_equal(cf[event_time >= 0, estimate], c(2.4, 2.4), tolerance = 1e-8)
  expect_equal(cf[event_time == -2, estimate], 0, tolerance = 1e-8)
  expect_equal(attr(es_int, "avg_post_att")$estimate, 2.4, tolerance = 1e-8)
})

test_that("att lm fallback matches fixest point estimate", {
  skip_if_not_installed("fixest")
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 3, kappa_post = 2)
  m_fx <- stacked:::.stackreg_fixest(stack, "uninsured", NULL, -1L, NULL,
                                      model = "att", fe = "saturated")
  m_lm <- stacked:::.stackreg_att_lm(stack, "uninsured", NULL)
  expect_equal(stacked:::.compute_static_att(m_fx)$estimate,
               stacked:::.compute_static_att(m_lm)$estimate,
               tolerance = 1e-8)
})

test_that("interacted fe validation errors are clear", {
  data(medicaid)
  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2)

  expect_error(
    stackreg(stack, "uninsured", fe = "interacted"),
    "unit_var and time_var"
  )
  skip_if_not_installed("fixest")
  expect_error(
    stackreg(stack, "uninsured", fe = "interacted",
             unit_var = "nope", time_var = "year"),
    "not found in data"
  )
})

test_that("duck: model = 'att' matches in-memory exactly; interacted errors", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 3, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 3, kappa_post = 2, duck = TRUE)

  for (cl in list("state", NULL)) {
    m_mem <- stackreg(mem_stack, "uninsured", cluster_var = cl, model = "att")
    m_duck <- stackreg(duck_stack, "uninsured", cluster_var = cl, model = "att")
    a_m <- attr(m_mem, "avg_post_att")
    a_d <- attr(m_duck, "avg_post_att")
    expect_equal(a_d$estimate, a_m$estimate, tolerance = 1e-8)
    expect_equal(a_d$se, a_m$se, tolerance = 1e-8)
  }

  # fe = "interacted" is now supported on duck stacks (via in-database FWL
  # demeaning; see test-duck-interacted.R for the exactness certification);
  # without a cluster it asks for one
  expect_error(
    stackreg(duck_stack, "uninsured", fe = "interacted",
             unit_var = "state", time_var = "year"),
    "requires cluster"
  )
  duck_disconnect(duck_stack)
})
