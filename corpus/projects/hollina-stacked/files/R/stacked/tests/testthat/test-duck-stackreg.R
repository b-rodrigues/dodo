# stackreg() on a duck stack must reproduce the in-memory fit to float
# tolerance: point estimates, SEs, full vcov, and avg_post_att

test_that("duck stackreg matches in-memory with clustered SEs (medicaid)", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 3, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 3, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem_stack, "uninsured", cluster_var = "state")
  m_duck <- stackreg(duck_stack, "uninsured", cluster_var = "state")
  expect_duck_model_equal(m_duck, m_mem)

  # stack_coefs works unchanged on the duck-backed model
  c_mem <- stack_coefs(m_mem)
  c_duck <- stack_coefs(m_duck)
  expect_equal(c_duck$estimate, c_mem$estimate, tolerance = 1e-8)
  expect_equal(c_duck$se, c_mem$se, tolerance = 1e-8)
  duck_disconnect(duck_stack)
})

test_that("duck stackreg matches in-memory with iid SEs (no cluster)", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 2, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 2, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem_stack, "uninsured")
  m_duck <- stackreg(duck_stack, "uninsured")
  expect_duck_model_equal(m_duck, m_mem)
  duck_disconnect(duck_stack)
})

test_that("duck stackreg matches in-memory on smoke (Dates, never-treated)", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(smoke)

  mem_stack <- build_stack(smoke, "date", "fips", "first_smoke_day",
                           kappa_pre = 2, kappa_post = 4,
                           control_type = "never_treated")
  duck_stack <- build_stack(smoke, "date", "fips", "first_smoke_day",
                            kappa_pre = 2, kappa_post = 4,
                            control_type = "never_treated", duck = TRUE)

  m_mem <- stackreg(mem_stack, "dietal_pm25", cluster_var = "fips")
  m_duck <- stackreg(duck_stack, "dietal_pm25", cluster_var = "fips")
  expect_duck_model_equal(m_duck, m_mem)
  duck_disconnect(duck_stack)
})

test_that("duck stackreg matches in-memory with survey weights (acs_micro panel)", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(acs_micro)

  mem_stack <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                           kappa_pre = 2, kappa_post = 1, weight_var = "perwt")
  duck_stack <- build_stack(acs_micro, "year", "statefip", "adopt_year",
                            kappa_pre = 2, kappa_post = 1, weight_var = "perwt",
                            duck = TRUE)

  m_mem <- stackreg(mem_stack, "uninsured", cluster_var = "statefip")
  m_duck <- stackreg(duck_stack, "uninsured", cluster_var = "statefip")
  expect_duck_model_equal(m_duck, m_mem)
  duck_disconnect(duck_stack)
})

test_that("duck stackreg supports non-default ref_period and validates it", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 3, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 3, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem_stack, "uninsured", cluster_var = "state",
                    ref_period = -2L)
  m_duck <- stackreg(duck_stack, "uninsured", cluster_var = "state",
                     ref_period = -2L)
  expect_duck_model_equal(m_duck, m_mem)

  expect_error(
    stackreg(duck_stack, "uninsured", ref_period = -10L),
    "Reference period -10 not found"
  )
  expect_error(
    stackreg(duck_stack, "uninsured", covariates = "year"),
    "covariates.*not yet supported"
  )
  duck_disconnect(duck_stack)
})

test_that("duck stack_levels matches in-memory", {
  skip_if_no_duck()
  data(medicaid)

  mem_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                           kappa_pre = 3, kappa_post = 2)
  duck_stack <- build_stack(medicaid, "year", "state", "adopt_year",
                            kappa_pre = 3, kappa_post = 2, duck = TRUE)

  lv_mem <- stack_levels(mem_stack, "uninsured")
  lv_duck <- stack_levels(duck_stack, "uninsured")
  expect_equal(as.data.frame(lv_duck), as.data.frame(lv_mem),
               tolerance = 1e-8)
  duck_disconnect(duck_stack)
})
