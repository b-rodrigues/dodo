# Stata 19 Survey Data Reference Manual — estat
# https://www.stata.com/manuals/svyestat.pdf
#
# Examples 1-7: estat svyset, effects, lceffects, size, sd, cv, strata
# (missing & scaled), gof (Archer-Lemeshow), and vce, plus R oracles.

test_that("estat manual 006: examples 1-4 effects, size, sd, cv, srssubpop, meff, lceffects", {
  res <- run_manual_example(
    c(
      'display "EX1"',
      'use "nhanes2.dta", clear',
      "svy: mean tcresult tgresult",
      'display "EX1_SVY"',
      "estat svyset",
      'display "EX1_EFF"',
      "estat effects, deff deft meff meft",
      'display "EX1_SIZE"',
      "estat size",
      'display "EX1_OVER"',
      "svy: mean tcresult, over(sex)",
      "estat size",
      "estat sd",
      "estat cv",
      'display "EX2_NH"',
      'use "nhanes2b.dta", clear',
      "svy: mean iron, over(sex)",
      "estat effects",
      'display "EX2_NH_SUB"',
      "estat effects, srssubpop",
      'display "EX2_NM"',
      'use "nmihs.dta", clear',
      "svy: mean birthwgt, over(race)",
      "estat effects",
      'display "EX2_NM_SUB"',
      "estat effects, srssubpop",
      'display "EX3"',
      'use "nhanes2b.dta", clear',
      "svy: mean zinc, over(sex)",
      "estat effects, meff meft",
      'display "EX4"',
      'use "nhanes2.dta", clear',
      "svy: mean tcresult, over(sex)",
      "estat lceffects tcresult#1.sex - tcresult#2.sex, deff deft meff meft",
      'display "LC_EST=" %16.10g r(estimate)',
      'display "LC_SE=" %16.10g r(se)',
      'display "LC_DEFF=" %16.10g r(deff)',
      'display "LC_DEFT=" %16.10g r(deft)',
      'display "LC_MEFF=" %16.10g r(meff)',
      'display "LC_MEFT=" %16.10g r(meft)'
    ),
    data = c("nhanes2", "nhanes2b", "nmihs")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1eff <- manual_section(res, "EX1_EFF", "EX1_SIZE")
  expect_manual_row_approx(e1eff, "^\\s*tcresult\\s+", c(211.3975, 1.252274, 3.57141, 1.88982, 3.46105, 1.86039), tol = 1e-3)
  expect_manual_row_approx(e1eff, "^\\s*tgresult\\s+", c(138.576, 2.071934, 2.35697, 1.53524, 2.32821, 1.52585), tol = 1e-3)

  e1sz <- manual_section(res, "EX1_SIZE", "EX1_OVER")
  expect_manual_row_approx(e1sz, "^\\s*tcresult\\s+", c(211.3975, 1.252274, 5050, 56820832), tol = 1)

  e1ov <- manual_section(res, "EX1_OVER", "EX2_NH")
  expect_manual_row_approx(e1ov, "^\\s*Male\\s+", c(210.7937, 1.312967, 4915, 56159480), tol = 1)
  expect_manual_row_approx(e1ov, "^\\s*Female\\s+", c(215.2188, 1.193853, 5436, 60998033), tol = 1)
  expect_manual_output_match(e1ov, "45\\.79065")
  expect_manual_output_match(e1ov, "50\\.72563")
  expect_manual_output_match(e1ov, "\\.622868")
  expect_manual_output_match(e1ov, "\\.554716")

  e2nh <- manual_section(res, "EX2_NH", "EX2_NH_SUB")
  expect_manual_row_approx(e2nh, "^\\s*Male\\s+", c(104.7969, 0.557267, 1.36097, 1.16661), tol = 1e-3)
  expect_manual_row_approx(e2nh, "^\\s*Female\\s+", c(97.16247, 0.6743344, 2.01403, 1.41916), tol = 1e-3)

  e2nhs <- manual_section(res, "EX2_NH_SUB", "EX2_NM")
  expect_manual_row_approx(e2nhs, "^\\s*Male\\s+", c(104.7969, 0.557267, 1.348, 1.16104), tol = 1e-3)
  expect_manual_row_approx(e2nhs, "^\\s*Female\\s+", c(97.16247, 0.6743344, 2.03132, 1.42524), tol = 1e-3)

  e2nm <- manual_section(res, "EX2_NM", "EX2_NM_SUB")
  expect_manual_row_approx(e2nm, "^\\s*nonblack\\s+", c(3402.32, 7.609532, 1.44376, 1.20157), tol = 1e-2)
  expect_manual_row_approx(e2nm, "^\\s*black\\s+", c(3127.834, 6.529814, 0.172041, 0.414778), tol = 1e-2)

  e2nms <- manual_section(res, "EX2_NM_SUB", "EX3")
  expect_manual_row_approx(e2nms, "^\\s*nonblack\\s+", c(3402.32, 7.609532, 0.826842, 0.909308), tol = 1e-2)
  expect_manual_row_approx(e2nms, "^\\s*black\\s+", c(3127.834, 6.529814, 0.528963, 0.727298), tol = 1e-2)

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_row_approx(e3, "^\\s*Male\\s+", c(90.74543, 0.5850741, 6.28254, 2.5065), tol = 1e-3)
  expect_manual_row_approx(e3, "^\\s*Female\\s+", c(83.8635, 0.4689532, 6.32648, 2.51525), tol = 1e-3)

  expect_manual_num_approx(res, "LC_EST", -4.425109, tol = 1e-3)
  expect_manual_num_approx(res, "LC_SE", 1.086786, tol = 1e-3)
  expect_manual_num_approx(res, "LC_DEFF", 1.31241, tol = 1e-3)
  expect_manual_num_approx(res, "LC_DEFT", 1.1456, tol = 1e-3)
  expect_manual_num_approx(res, "LC_MEFF", 1.27473, tol = 1e-3)
  expect_manual_num_approx(res, "LC_MEFT", 1.12904, tol = 1e-3)
})

test_that("estat manual 006: examples 5-7 Neyman allocation, estat strata, estat gof, estat vce", {
  res <- run_manual_example(
    c(
      'display "EX5"',
      'use "nmihs.dta", clear',
      "svyset [pw=finwgt], strata(stratan)",
      "svy: mean birthwgt, over(stratan)",
      "estat size",
      "matrix p_obs = 100 * r(_N)/e(N)",
      "matrix nsubp = r(_N_subp)",
      "estat sd",
      "matrix p_neyman = 100 * hadamard(nsubp,r(sd))/el(nsubp*r(sd)',1,1)",
      'display "NEY6=" %8.2f el(p_neyman,1,6)',
      'display "OBS6=" %8.2f el(p_obs,1,6)',
      'display "EX6_MISS"',
      'use "strata5.dta", clear',
      "svy: total y",
      "estat strata",
      'display "EX6_SCALED"',
      "svyset, singleunit(scaled) noclear",
      "svy: total y",
      "estat strata",
      'display "EX7"',
      'use "nhanes2d.dta", clear',
      "svy: logistic highbp height weight age female",
      "estat gof",
      'display "GOF_F=" %12.6f r(F)',
      'display "GOF_DF1=" r(df1)',
      'display "GOF_DF2=" r(df2)',
      'display "GOF_P=" %12.6f r(p)',
      "estat vce, correlation"
    ),
    data = c("nmihs", "strata5", "nhanes2d")
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "OBS6", 33.2, tol = 0.1)
  expect_manual_num_approx(res, "NEY6", 62.0, tol = 0.2)

  e6m <- manual_section(res, "EX6_MISS", "EX6_SCALED")
  expect_manual_row_approx(e6m, "^\\s*1\\s+", c(0, 1, 4), tol = 0)
  expect_manual_row_approx(e6m, "^\\s*2\\s+", c(1, 0, 10), tol = 0)
  expect_manual_row_approx(e6m, "^\\s*3\\s+", c(0, 3, 29), tol = 0)
  expect_manual_row_approx(e6m, "^\\s*4\\s+", c(2, 0, 110), tol = 0)
  expect_manual_row_approx(e6m, "^\\s*5\\s+", c(204, 311, 865), tol = 0)

  e6s <- manual_section(res, "EX6_SCALED", "EX7")
  expect_manual_row_approx(e6s, "^\\s*5\\s+", c(204, 311, 865, 1.58), tol = 0.01)

  expect_manual_num_approx(res, "GOF_F", 5.32, tol = 0.05)
  expect_manual_num_approx(res, "GOF_DF1", 9, tol = 0)
  expect_manual_num_approx(res, "GOF_DF2", 23, tol = 0)
  expect_manual_num_approx(res, "GOF_P", 0.0006, tol = 0.0002)
})

test_that("estat manual 006: R oracle verifies DEFF/DEFT on nhanes2", {
  d <- load_svy_dta("nhanes2")
  dc <- d[!is.na(d$tcresult) & !is.na(d$tgresult), ]
  des <- survey::svydesign(id = ~psu, strata = ~strata, weights = ~finalwgt, data = dc, nest = TRUE)
  rm <- survey::svymean(~tcresult + tgresult, des, deff = "replace")
  r_deff <- as.numeric(survey::deff(rm))
  r_deft <- sqrt(r_deff)

  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "svy: mean tcresult tgresult",
      "estat effects, deff deft",
      "matrix D = r(deff)",
      "matrix T = r(deft)",
      'display "D1=" %16.10g el(D,1,1)',
      'display "D2=" %16.10g el(D,1,2)',
      'display "T1=" %16.10g el(T,1,1)',
      'display "T2=" %16.10g el(T,1,2)'
    ),
    data = "nhanes2"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "D1", r_deff[1], tol = 1e-4)
  expect_manual_num_approx(res, "D2", r_deff[2], tol = 1e-4)
  expect_manual_num_approx(res, "T1", r_deft[1], tol = 1e-4)
  expect_manual_num_approx(res, "T2", r_deft[2], tol = 1e-4)
})
