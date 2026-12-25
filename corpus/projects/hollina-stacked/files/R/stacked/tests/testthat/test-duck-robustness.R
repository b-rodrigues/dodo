# Missing data and multicollinearity: the duck backend must neither crash
# (the "matrix would not invert" failure mode of early database-regression
# implementations) nor silently diverge from the in-memory path.

make_messy_medicaid <- function() {
  data(medicaid, envir = environment())
  md <- data.table::as.data.table(medicaid)
  set.seed(7)
  md[sample(.N, 40), uninsured := NA]                       # missing outcomes
  md[, clvar := statefip]
  md[sample(.N, 30), clvar := NA]                           # missing cluster
  md
}

test_that("duck handles missing outcomes exactly like feols", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  md <- make_messy_medicaid()

  mem <- build_stack(md, "year", "state", "adopt_year",
                     kappa_pre = 3, kappa_post = 2)
  duck <- build_stack(md, "year", "state", "adopt_year",
                      kappa_pre = 3, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem, "uninsured", cluster_var = "state")
  m_duck <- stackreg(duck, "uninsured", cluster_var = "state")
  expect_duck_model_equal(m_duck, m_mem)
  duck_disconnect(duck)
})

test_that("duck drops missing-cluster observations with a warning, matching feols", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  md <- make_messy_medicaid()

  mem <- build_stack(md, "year", "state", "adopt_year",
                     kappa_pre = 3, kappa_post = 2)
  duck <- build_stack(md, "year", "state", "adopt_year",
                      kappa_pre = 3, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem, "uninsured", cluster_var = "clvar")
  expect_warning(
    m_duck <- stackreg(duck, "uninsured", cluster_var = "clvar"),
    "missing 'clvar'"
  )
  # with the NULL-cluster rows removed, SEs (not just point estimates) match
  expect_duck_model_equal(m_duck, m_mem)
  duck_disconnect(duck)
})

test_that("all-treated designs are rejected at build time on both paths", {
  skip_if_no_duck()

  # every unit adopts in year 4 and there are no controls: the lone
  # sub-experiment is unidentified, so build_stack refuses to create the
  # degenerate stack (previously it was built and left the collinearity for
  # the regression to stumble over)
  at <- data.table::data.table(
    id = rep(1:6, each = 6), year = rep(1:6, 6), adopt = 4L
  )
  at[, y := id + year + 3 * (year >= 4) + 0.1 * id * year]

  expect_error(
    build_stack(at, "year", "id", "adopt", kappa_pre = 1, kappa_post = 1),
    "No sub-experiment has both treated and control units"
  )
  expect_error(
    build_stack(at, "year", "id", "adopt", kappa_pre = 1, kappa_post = 1,
                duck = TRUE),
    "No sub-experiment has both treated and control units"
  )
})

test_that("missing outcomes + missing cluster + model = 'att' all combine", {
  skip_if_no_duck()
  skip_if_not_installed("fixest")
  md <- make_messy_medicaid()

  mem <- build_stack(md, "year", "state", "adopt_year",
                     kappa_pre = 3, kappa_post = 2)
  duck <- build_stack(md, "year", "state", "adopt_year",
                      kappa_pre = 3, kappa_post = 2, duck = TRUE)

  m_mem <- stackreg(mem, "uninsured", cluster_var = "clvar", model = "att")
  suppressWarnings(
    m_duck <- stackreg(duck, "uninsured", cluster_var = "clvar", model = "att")
  )
  a_m <- attr(m_mem, "avg_post_att")
  a_d <- attr(m_duck, "avg_post_att")
  expect_equal(a_d$estimate, a_m$estimate, tolerance = 1e-8)
  expect_equal(a_d$se, a_m$se, tolerance = 1e-8)
  duck_disconnect(duck)
})
