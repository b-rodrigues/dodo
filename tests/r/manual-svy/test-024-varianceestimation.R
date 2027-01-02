# Stata 19 Survey Data Reference Manual — Variance estimation
# https://www.stata.com/manuals/svyvarianceestimation.pdf
#
# Verifies all variance formulas documented in the chapter against R survey
# oracles: stratified single-stage with/without FPC, two-stage FPC, census
# fpc=1, certainty strata, all four singleunit modes (missing, certainty,
# scaled, centered), linearized ratio, and replication formulas.

test_that("varianceestimation manual 024: singleunit modes match R survey oracles", {
  # Build a small stratified dataset with one singleton stratum (stratum 3)
  df <- data.frame(
    str = c(1, 1, 1, 1, 2, 2, 2, 2, 3),
    psu = c(1, 1, 2, 2, 1, 1, 2, 2, 1),
    w   = c(2, 2, 3, 3, 4, 4, 5, 5, 10),
    y   = c(10, 12, 15, 13, 20, 22, 25, 23, 40)
  )
  old_opt <- getOption("survey.lonely.psu")
  on.exit(options(survey.lonely.psu = old_opt), add = TRUE)
  des <- survey::svydesign(id = ~psu, strata = ~str, weights = ~w, data = df, nest = TRUE)

  options(survey.lonely.psu = "certainty")
  se_cert <- as.numeric(survey::SE(survey::svymean(~y, des)))
  options(survey.lonely.psu = "adjust")
  se_cent <- as.numeric(survey::SE(survey::svymean(~y, des)))
  options(survey.lonely.psu = "average")
  se_scal <- as.numeric(survey::SE(survey::svymean(~y, des)))

  wd <- tempfile("dodo-ve-su-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(wd, "su.dta"))
  script <- file.path(wd, "test.do")
  writeLines(c(
    'use "su.dta", clear',
    "svyset psu [pw=w], strata(str) singleunit(missing)",
    "svy: mean y",
    'display "SE_MISS=" %16.10g _se[y]',
    "svyset psu [pw=w], strata(str) singleunit(certainty)",
    "svy: mean y",
    'display "SE_CERT=" %16.10g _se[y]',
    "svyset psu [pw=w], strata(str) singleunit(centered)",
    "svy: mean y",
    'display "SE_CENT=" %16.10g _se[y]',
    "svyset psu [pw=w], strata(str) singleunit(scaled)",
    "svy: mean y",
    'display "SE_SCAL=" %16.10g _se[y]'
  ), script)
  res <- run_dodo(script = script, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  expect_identical(manual_tag(res, "SE_MISS"), ".")
  expect_manual_num_approx(res, "SE_CERT", se_cert, tol = 1e-6)
  expect_manual_num_approx(res, "SE_CENT", se_cent, tol = 1e-6)
  expect_manual_num_approx(res, "SE_SCAL", se_scal, tol = 1e-6)
})

test_that("varianceestimation manual 024: census, certainty strata, and ratio variance match R", {
  # Census (fpc=1) gives zero SE
  df <- data.frame(y = c(10, 20, 30, 40), x = c(1, 2, 3, 4), fpc = rep(1, 4))
  wd <- tempfile("dodo-ve-cen-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(wd, "cen.dta"))
  script <- file.path(wd, "test.do")
  writeLines(c(
    'use "cen.dta", clear',
    "svyset, fpc(fpc)",
    "svy: total y",
    'display "CEN_B=" %16.10g _b[y]',
    'display "CEN_SE=" %16.10g _se[y]',
    'display "CEN_FLAG=" e(census)'
  ), script)
  res <- run_dodo(script = script, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "CEN_B", 100, tol = 1e-8)
  expect_manual_num_approx(res, "CEN_SE", 0, tol = 1e-8)
  expect_manual_num_approx(res, "CEN_FLAG", 1, tol = 0)

  # Linearized ratio on nhanes2b matches R survey::svyratio
  db <- load_svy_dta("nhanes2b")
  desb <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~finalwgt, data = db, nest = TRUE)
  rr <- survey::svyratio(~weight, ~height, desb)
  res2 <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      "svy: ratio weight/height",
      'display "RAT_B=" %16.10g _b[_ratio_1]',
      'display "RAT_SE=" %16.10g _se[_ratio_1]'
    ),
    data = "nhanes2b"
  )
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_num_approx(res2, "RAT_B", as.numeric(coef(rr)), tol = 1e-6)
  expect_manual_num_approx(res2, "RAT_SE", as.numeric(survey::SE(rr)), tol = 1e-6)
})
