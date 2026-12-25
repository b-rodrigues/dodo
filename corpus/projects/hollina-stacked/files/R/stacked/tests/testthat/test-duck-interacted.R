# fe = "interacted" on duck stacks: FWL demeaning in SQL + compressed cells
# must reproduce the in-memory fixest interacted fit exactly.
skip_if_no_duck()
skip_if_not_installed("fixest")

test_that("duck fe='interacted' matches the in-memory interacted fit (medicaid)", {
  data(medicaid)
  dt <- data.table::as.data.table(medicaid)
  stm <- build_stack(dt, time_var = "year", unit_var = "state",
                     adopt_var = "adopt_year", kappa_pre = 3, kappa_post = 2)
  md <- stackreg(stm, outcome_var = "uninsured", cluster_var = "state",
                 fe = "interacted", unit_var = "state", time_var = "year")

  sdk <- build_stack(dt, time_var = "year", unit_var = "state",
                     adopt_var = "adopt_year", kappa_pre = 3, kappa_post = 2,
                     duck = TRUE)
  dd <- stackreg(sdk, outcome_var = "uninsured", cluster_var = "state",
                 fe = "interacted")

  cm <- coef(md); cd <- coef(dd)
  shared <- intersect(names(cm), names(cd))
  expect_gt(length(shared), 3)
  expect_equal(cd[shared], cm[shared], tolerance = 1e-8)
  expect_equal(sqrt(diag(vcov(dd)))[shared], sqrt(diag(vcov(md)))[shared],
               tolerance = 1e-8)
  duck_disconnect(sdk)
})

test_that("duck fe='interacted' att model matches in-memory (smoke)", {
  data(smoke)
  dt <- data.table::as.data.table(smoke)
  stm <- build_stack(dt, time_var = "date", unit_var = "fips",
                     adopt_var = "first_smoke_day", kappa_pre = 2, kappa_post = 4,
                     control_type = "both")
  md <- stackreg(stm, outcome_var = "dietal_pm25", cluster_var = "fips",
                 fe = "interacted", unit_var = "fips", time_var = "date",
                 model = "att")
  sdk <- build_stack(dt, time_var = "date", unit_var = "fips",
                     adopt_var = "first_smoke_day", kappa_pre = 2, kappa_post = 4,
                     control_type = "both", duck = TRUE)
  dd <- stackreg(sdk, outcome_var = "dietal_pm25", cluster_var = "fips",
                 fe = "interacted", model = "att")
  nm <- intersect(names(coef(md)), names(coef(dd)))
  expect_equal(coef(dd)[nm], coef(md)[nm], tolerance = 1e-8)
  expect_equal(sqrt(diag(vcov(dd)))[nm], sqrt(diag(vcov(md)))[nm],
               tolerance = 1e-8)
  duck_disconnect(sdk)
})

test_that("duck fe='interacted' guards fire", {
  data(medicaid)
  dt <- data.table::as.data.table(medicaid)
  sdk <- build_stack(dt, time_var = "year", unit_var = "state",
                     adopt_var = "adopt_year", kappa_pre = 3, kappa_post = 2,
                     duck = TRUE)
  expect_error(stackreg(sdk, outcome_var = "uninsured", cluster_var = NULL,
                        fe = "interacted"), "requires cluster")
  duck_disconnect(sdk)
})
