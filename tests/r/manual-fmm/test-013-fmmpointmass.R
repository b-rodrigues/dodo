# Stata 19 Finite Mixture Models Reference Manual — fmm: pointmass
# https://www.stata.com/manuals/fmmfmmpointmass.pdf
#
# Quick starts:
#   fmm : (pointmass y) (poisson y x1 x2)
#   fmm : (pointmass y, lcprob(w1 w2)) (poisson y x1 x2)
#   fmm : (pointmass y, value(1)) (ologit y x1 x2)
# Plus errors when used alone or with non-integer value().

test_that("FMM manual 013 fmm: pointmass matches pscl::zeroinfl and R oracle", {
  fish2 <- as.data.frame(haven::read_dta(manual_data_path("fish2")))
  r_zip <- pscl::zeroinfl(count ~ persons + boat | child + camper, data = fish2, dist = "poisson")

  set.seed(1913)
  n <- 350L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  cls <- ifelse(runif(n) < 0.35, 1L, 2L)
  ystar <- 0.8 * x1 - 0.5 * x2 + rlogis(n)
  y_ol <- ifelse(cls == 1L, 1L, ifelse(ystar < -0.5, 1L, ifelse(ystar < 0.7, 2L, 3L)))
  df_ol <- data.frame(y = y_ol, x1 = x1, x2 = x2)
  X_ol <- cbind(x1, x2)
  o_ol <- fmm_r_mle(
    list(list(family = "pointmass", pm_val = 1, y = y_ol, X = X_ol),
         list(family = "ologit", y = y_ol, X = X_ol, cats = c(1, 2, 3))),
    lcbase = 2L,
    starts = list(c(-0.6, 0.8, -0.5, -0.5, log(1.2)))
  )

  res <- run_manual_example(
    c(
      'use "fish2.dta", clear',
      'display "ZIP_BEGIN"',
      "fmm, nolog: (pointmass count, lcprob(child camper)) (poisson count persons boat)",
      'display "ZIP_END"',
      'display "ZIP_LL=" %16.12g e(ll)',
      "capture noisily fmm: (pointmass count)",
      'display "ERR_ALONE=" _rc',
      "capture noisily fmm: (pointmass count, value(1.5)) (poisson count persons)",
      'display "ERR_NONINT=" _rc',
      'use "ol_pm.dta", clear',
      'display "OL_BEGIN"',
      "fmm, nolog: (pointmass y, value(1)) (ologit y x1 x2)",
      'display "OL_END"',
      'display "OL_LL=" %16.12g e(ll)'
    ),
    data = "fish2",
    dta_files = list("ol_pm.dta" = df_ol)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "ZIP_LL", as.numeric(logLik(r_zip)), tol = 1e-4)
  expect_equal(manual_num(res, "ERR_ALONE"), 198)
  expect_equal(manual_num(res, "ERR_NONINT"), 198)
  expect_manual_num_approx(res, "OL_LL", o_ol$ll, tol = 1e-2)
})
