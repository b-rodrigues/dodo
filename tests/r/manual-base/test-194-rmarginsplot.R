# Stata 19 Base Reference Manual — marginsplot
# https://www.stata.com/manuals/rmarginsplot.pdf
#
# Covers all 54 extractable manual example commands:
#   - Profile plots (anova & regress bpsystol agegrp##sex; margins agegrp; marginsplot)
#   - Interaction plots (margins agegrp#sex; marginsplot)
#   - Contrasts / discrete marginal effects (margins r.sex@agegrp; marginsplot, yline(0);
#     margins agegrp, dydx(sex))
#   - Three-way interactions (anova & regress bpsystol agegrp##sex##diabetes;
#     margins agegrp#sex#diabetes; marginsplot; legend(lastlabel(...));
#     by(diabetes); by(sex); margins r.diabetes@agegrp#sex; by(sex) yline(0))
#   - Continuous covariates & recast/recastci (logistic highbp sex##agegrp##c.bmi;
#     bmi=(10(5)65); xlabel(10(10)60); recast(line) recastci(rarea);
#     r.sex at bmi=(10(1)65); dydx(sex); sex##c.age##c.bmi; noci by(sex);
#     sex#agegrp at bmi=(10(5)60))
#   - Plots at every value of a continuous covariate (levelsof age; at(age=(`r(levels)')))
#   - Contrasts of at() groups (atcontrast(ar._at) marginswithin;
#     at((p25) bmi) at((p75) bmi); contrast(atcontrast(r._at) marginswithin))
#   - Controlling graph dimensions (xdimension(agegrp); bydimension(sex);
#     bydimension(bmi) xlabel(, angle(45)))
#   - Pairwise comparisons & horizontal (pwcompare mcompare(bonferroni);
#     horizontal unique xline(0) recast(scatter) yscale(reverse))
#   - Marginal effects (dydx(bmi) for agegrp, agegrp#sex, r.sex@agegrp)
#   - Subsetting results (margins i(2/4).agegrp)
#   - Multiple terms (margins agegrp sex; xdimension(agegrp sex) horizontal recast(scatter))
#   - Multiple at() options (at((mean) _all) at((asobserved) _all); dydx(sex);
#     contrast(atjoint marginswithin) mcompare(bonferroni))
#   - Adding scatterplots of the data (auto.dta; generate tons; format; separate;
#     regress mpg foreign##c.tons##c.tons; addplot(...); over(r.for))

tol_nh_ols <- c(1e-4, 5e-6, 1e-2, 1e-3, 1e-4, 1e-4)
tol_nh_con <- c(1e-5, 5e-6, 1e-4, 1e-4)

mp_count <- function(pat, s) {
  m <- gregexpr(pat, s, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1] == -1L) 0L else length(m)
}

mp_read_svg <- function(res, fname) {
  p <- file.path(res$workdir, fname)
  if (!file.exists(p)) return("")
  paste(readLines(p, warn = FALSE), collapse = "\n")
}

# Count vertical CI stem <line> elements inside the plot area (excluding plot
# frame edges and short axis tick marks).
mp_count_ci_lines <- function(svg) {
  lines <- regmatches(svg, gregexpr("<line [^>]+/>", svg, perl = TRUE))[[1]]
  if (length(lines) == 0L) return(0L)
  n <- 0L
  for (ln in lines) {
    get_num <- function(attr) {
      m <- regexpr(paste0(attr, '="([-0-9.]+)"'), ln, perl = TRUE)
      if (m == -1L) return(NA_real_)
      s <- regmatches(ln, m)
      as.numeric(sub(paste0(attr, '="([-0-9.]+)"'), "\\1", s, perl = TRUE))
    }
    x1 <- get_num("x1"); x2 <- get_num("x2")
    y1 <- get_num("y1"); y2 <- get_num("y2")
    if (any(is.na(c(x1, x2, y1, y2)))) next
    if (grepl("stroke-dasharray=", ln, fixed = TRUE)) next
    if (grepl("#e6ecec", ln, fixed = TRUE)) next
    if (grepl("#444444", ln, fixed = TRUE)) next
    # Vertical segment inside plot (not full y-axis border height >= 350)
    if (abs(x1 - x2) < 0.5 && abs(y2 - y1) > 3 && abs(y2 - y1) < 350) {
      n <- n + 1L
    }
  }
  n
}

test_that("marginsplot: profile, interaction, and contrast plots after anova/regress", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "anova bpsystol agegrp##sex",
      "regress bpsystol agegrp##sex",
      "margins agegrp",
      "marginsplot",
      "graph export profile.svg, replace",
      "margins agegrp#sex",
      "marginsplot",
      "graph export interaction.svg, replace",
      "margins r.sex@agegrp",
      "marginsplot, yline(0)",
      "graph export contrast.svg, replace",
      "margins agegrp, dydx(sex)"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual p. 8 ANOVA table checks
  expect_manual_output_match(res, "Number of obs\\s*=\\s*10,351")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.2497")

  # Manual p. 9 margins agegrp table (slice before r.sex@agegrp / dydx(sex))
  idx_mp <- grep("^Predictive margins", res$lines)
  idx_cm <- grep("^Contrasts of predictive margins", res$lines)
  blk_mp <- list(lines = res$lines[idx_mp[1]:(idx_cm[1] - 1L)])
  expect_manual_row_approx(blk_mp, "^\\s*20[-–] ?29\\s+",
    c(117.2684, 0.419845, 279.31, 0.000, 116.4454, 118.0914),
    tol = tol_nh_ols, label = "agegrp 20-29")
  expect_manual_row_approx(blk_mp, "^\\s*30[-–] ?39\\s+",
    c(120.2383, 0.5020813, 239.48, 0.000, 119.2541, 121.2225),
    tol = tol_nh_ols, label = "agegrp 30-39")
  expect_manual_row_approx(blk_mp, "^\\s*40[-–] ?49\\s+",
    c(126.9255, 0.56699, 223.86, 0.000, 125.8141, 128.0369),
    tol = tol_nh_ols, label = "agegrp 40-49")
  expect_manual_row_approx(blk_mp, "^\\s*50[-–] ?59\\s+",
    c(135.682, 0.5628593, 241.06, 0.000, 134.5787, 136.7853),
    tol = tol_nh_ols, label = "agegrp 50-59")
  expect_manual_row_approx(blk_mp, "^\\s*60[-–] ?69\\s+",
    c(141.5285, 0.3781197, 374.30, 0.000, 140.7873, 142.2696),
    tol = tol_nh_ols, label = "agegrp 60-69")
  expect_manual_row_approx(blk_mp, "^\\s*70\\+\\s+",
    c(148.1096, 0.6445073, 229.80, 0.000, 146.8463, 149.373),
    tol = tol_nh_ols, label = "agegrp 70+")

  # Manual p. 11 r.sex@agegrp contrast table
  expect_manual_row_approx(res, "^\\s*\\(Female vs Male\\)[@ ]20[-–] ?29\\s+",
    c(-12.60132, 0.8402299, -14.24833, -10.9543),
    tol = tol_nh_con, label = "r.sex@agegrp 20-29")
  expect_manual_row_approx(res, "^\\s*\\(Female vs Male\\)[@ ]70\\+\\s+",
    c(3.264762, 1.293325, 0.729594, 5.79993),
    tol = tol_nh_con, label = "r.sex@agegrp 70+")

  # Results-window messages
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+agegrp\\s*$")
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+agegrp\\s+sex\\s*$")

  # SVG assertions: profile.svg
  expect_manual_plot_saved(res, "profile.svg")
  prof_svg <- mp_read_svg(res, "profile.svg")
  expect_equal(mp_count("<circle ", prof_svg), 6L, info = "profile.svg should plot 6 agegrp margins")
  expect_true(grepl('<path d="M ', prof_svg, fixed = TRUE), info = "profile.svg missing connected line path")
  expect_gte(mp_count_ci_lines(prof_svg), 6L)
  expect_true(grepl("Predictive margins", prof_svg, fixed = TRUE), info = "profile.svg missing title 'Predictive margins'")
  expect_true(grepl("Age group", prof_svg, fixed = TRUE), info = "profile.svg missing x-axis title 'Age group'")
  expect_true(grepl("Linear prediction", prof_svg, fixed = TRUE), info = "profile.svg missing y-axis title 'Linear prediction'")
  expect_true(grepl("20[-–]29", prof_svg, perl = TRUE), info = "profile.svg missing value label '20-29'")
  expect_true(grepl("70\\+", prof_svg, perl = TRUE), info = "profile.svg missing value label '70+'")

  # SVG assertions: interaction.svg
  expect_manual_plot_saved(res, "interaction.svg")
  int_svg <- mp_read_svg(res, "interaction.svg")
  expect_equal(mp_count("<circle ", int_svg), 12L, info = "interaction.svg should plot 12 agegrp#sex margins")
  expect_gte(mp_count('<path d="M ', int_svg), 2L)
  expect_gte(mp_count_ci_lines(int_svg), 12L)
  expect_true(grepl("Male", int_svg, fixed = TRUE), info = "interaction.svg missing legend label 'Male'")
  expect_true(grepl("Female", int_svg, fixed = TRUE), info = "interaction.svg missing legend label 'Female'")
  expect_true(grepl("Age group", int_svg, fixed = TRUE), info = "interaction.svg missing x-axis title 'Age group'")

  # SVG assertions: contrast.svg
  expect_manual_plot_saved(res, "contrast.svg")
  con_svg <- mp_read_svg(res, "contrast.svg")
  expect_equal(mp_count("<circle ", con_svg), 6L, info = "contrast.svg should plot 6 r.sex@agegrp contrasts")
  expect_gte(mp_count_ci_lines(con_svg), 6L)
  expect_true(grepl('data-yline="0"', con_svg, fixed = TRUE), info = "contrast.svg missing yline(0) reference line")
  expect_true(grepl("stroke-dasharray=", con_svg, fixed = TRUE), info = "contrast.svg yline(0) should be dashed")
  expect_true(grepl("Contrasts of linear prediction", con_svg, fixed = TRUE), info = "contrast.svg missing y-axis title")
})

test_that("marginsplot: three-way interactions, legend(lastlabel), and by()", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "anova bpsystol agegrp##sex##diabetes",
      "regress bpsystol agegrp##sex##diabetes",
      "margins agegrp#sex#diabetes",
      "marginsplot",
      "graph export threeway.svg, replace",
      'marginsplot, legend(lastlabel(1 "Nondiabetic males") lastlabel(2 "Diabetic males") lastlabel(3 "Nondiabetic females") lastlabel(4 "Diabetic females"))',
      "graph export threeway_leg.svg, replace",
      "marginsplot, by(diabetes)",
      "graph export threeway_by_diab.svg, replace",
      "marginsplot, by(sex)",
      "graph export threeway_by_sex.svg, replace",
      "margins r.diabetes@agegrp#sex",
      "marginsplot, by(sex) yline(0)",
      "graph export threeway_con_sex.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*10,349")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.2572")
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+agegrp\\s+sex\\s+diabetes\\s*$")

  expect_manual_plot_saved(res, "threeway.svg")
  tw_svg <- mp_read_svg(res, "threeway.svg")
  expect_equal(mp_count("<circle ", tw_svg), 24L, info = "threeway.svg should plot 24 agegrp#sex#diabetes margins")
  expect_gte(mp_count('<path d="M ', tw_svg), 4L)
  expect_gte(mp_count_ci_lines(tw_svg), 24L)
  expect_true(grepl("Not diabetic", tw_svg, fixed = TRUE), info = "threeway.svg missing 'Not diabetic' legend entry")
  expect_true(grepl("Diabetic", tw_svg, fixed = TRUE), info = "threeway.svg missing 'Diabetic' legend entry")

  expect_manual_plot_saved(res, "threeway_leg.svg")
  twl_svg <- mp_read_svg(res, "threeway_leg.svg")
  expect_equal(mp_count("<circle ", twl_svg), 24L)
  expect_true(grepl("Nondiabetic males", twl_svg, fixed = TRUE), info = "threeway_leg.svg missing custom legend label 1")
  expect_true(grepl("Diabetic males", twl_svg, fixed = TRUE), info = "threeway_leg.svg missing custom legend label 2")
  expect_true(grepl("Nondiabetic females", twl_svg, fixed = TRUE), info = "threeway_leg.svg missing custom legend label 3")
  expect_true(grepl("Diabetic females", twl_svg, fixed = TRUE), info = "threeway_leg.svg missing custom legend label 4")

  expect_manual_plot_saved(res, "threeway_by_diab.svg")
  twbd_svg <- mp_read_svg(res, "threeway_by_diab.svg")
  expect_equal(mp_count("<circle ", twbd_svg), 24L)
  expect_true(grepl("Not diabetic", twbd_svg, fixed = TRUE), info = "threeway_by_diab.svg missing panel title 'Not diabetic'")
  expect_true(grepl("Diabetic", twbd_svg, fixed = TRUE), info = "threeway_by_diab.svg missing panel title 'Diabetic'")
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', twbd_svg), 2L)

  expect_manual_plot_saved(res, "threeway_by_sex.svg")
  twbs_svg <- mp_read_svg(res, "threeway_by_sex.svg")
  expect_equal(mp_count("<circle ", twbs_svg), 24L)
  expect_true(grepl("Male", twbs_svg, fixed = TRUE), info = "threeway_by_sex.svg missing panel title 'Male'")
  expect_true(grepl("Female", twbs_svg, fixed = TRUE), info = "threeway_by_sex.svg missing panel title 'Female'")
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', twbs_svg), 2L)

  expect_manual_plot_saved(res, "threeway_con_sex.svg")
  twcs_svg <- mp_read_svg(res, "threeway_con_sex.svg")
  expect_equal(mp_count("<circle ", twcs_svg), 12L)
  expect_true(grepl('data-yline="0"', twcs_svg, fixed = TRUE), info = "threeway_con_sex.svg missing yline(0)")
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', twcs_svg), 2L)
})

test_that("marginsplot: continuous covariates, recast(line), recastci(rarea), noci, by(sex)", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp sex##agegrp##c.bmi",
      "margins sex, at(bmi=(10(5)65))",
      "marginsplot, xlabel(10(10)60)",
      "graph export bmi_default.svg, replace",
      "marginsplot, xlabel(10(10)60) recast(line) recastci(rarea)",
      "graph export bmi_recast.svg, replace",
      "margins r.sex, at(bmi=(10(1)65))",
      "margins, at(bmi=(10(1)65)) dydx(sex)",
      "logistic highbp sex##c.age##c.bmi",
      "margins sex, at(bmi=(10(5)60) age=(20(10)70))",
      "marginsplot, noci by(sex)",
      "graph export bmi_age_noci.svg, replace",
      "logistic highbp sex##agegrp##c.bmi",
      "margins sex#agegrp, at(bmi=(10(5)60))",
      "marginsplot, noci by(sex)",
      "graph export bmi_agegrp_noci.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*10,351")
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+bmi\\s+sex\\s*$")

  expect_manual_plot_saved(res, "bmi_default.svg")
  bd_svg <- mp_read_svg(res, "bmi_default.svg")
  expect_equal(mp_count("<circle ", bd_svg), 24L, info = "bmi_default.svg should plot 24 points (12 bmi x 2 sex)")
  expect_gte(mp_count('<path d="M ', bd_svg), 2L)
  expect_gte(mp_count_ci_lines(bd_svg), 24L)
  expect_true(grepl("Pr\\(highbp\\)", bd_svg, perl = TRUE), info = "bmi_default.svg missing y-axis title 'Pr(highbp)'")
  expect_true(grepl(">10</text>", bd_svg, fixed = TRUE), info = "bmi_default.svg missing xlabel 10")
  expect_true(grepl(">60</text>", bd_svg, fixed = TRUE), info = "bmi_default.svg missing xlabel 60")

  expect_manual_plot_saved(res, "bmi_recast.svg")
  br_svg <- mp_read_svg(res, "bmi_recast.svg")
  expect_equal(mp_count("<circle ", br_svg), 0L, info = "recast(line) should suppress <circle> markers")
  expect_gte(mp_count('<path d="M ', br_svg), 4L) # 2 lines + 2 rarea polygons
  expect_true(grepl("fill-opacity=|opacity=|<polygon", br_svg, perl = TRUE), info = "recastci(rarea) should draw shaded area")

  expect_manual_plot_saved(res, "bmi_age_noci.svg")
  ba_svg <- mp_read_svg(res, "bmi_age_noci.svg")
  expect_equal(mp_count_ci_lines(ba_svg), 0L, info = "noci should suppress CI segments")
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', ba_svg), 2L)
  expect_gte(mp_count('<path d="M ', ba_svg), 12L) # 6 ages x 2 sexes

  expect_manual_plot_saved(res, "bmi_agegrp_noci.svg")
  bag_svg <- mp_read_svg(res, "bmi_agegrp_noci.svg")
  expect_equal(mp_count_ci_lines(bag_svg), 0L, info = "noci should suppress CI segments")
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', bag_svg), 2L)
  expect_gte(mp_count('<path d="M ', bag_svg), 12L) # 6 agegrps x 2 sexes
})

test_that("marginsplot: levelsof age and at(age=(`r(levels)'))", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp sex##c.age##c.bmi",
      "levelsof age",
      "margins sex, at(age=(`r(levels)'))",
      'display "R_K_AT=" r(k_at)',
      "matrix ATL = r(at)",
      'display "R_AT_ROWS=" rowsof(ATL)'
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_K_AT"), 1)
  expect_equal(manual_num(res, "R_AT_ROWS"), 55) # ages 20..74
})

test_that("marginsplot: contrasts of at() groups and multiple at() options", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp sex##agegrp##c.bmi",
      "margins sex, at(bmi=(10(5)65)) contrast(atcontrast(ar._at) marginswithin)",
      "marginsplot",
      "graph export atcon_ar.svg, replace",
      "margins agegrp, at((p25) bmi) at((p75) bmi)",
      "marginsplot",
      "graph export multi_at.svg, replace",
      "margins agegrp, at((p25) bmi) at((p75) bmi) contrast(atcontrast(r._at) marginswithin)",
      "marginsplot",
      "graph export multi_at_con.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multiple at\\(\\) options specified")

  expect_manual_plot_saved(res, "atcon_ar.svg")
  ac_svg <- mp_read_svg(res, "atcon_ar.svg")
  expect_equal(mp_count("<circle ", ac_svg), 22L, info = "atcon_ar.svg should plot 11 adjacent diffs x 2 sexes")
  expect_gte(mp_count('<path d="M ', ac_svg), 2L)

  expect_manual_plot_saved(res, "multi_at.svg")
  ma_svg <- mp_read_svg(res, "multi_at.svg")
  expect_equal(mp_count("<circle ", ma_svg), 12L, info = "multi_at.svg should plot 6 agegrps x 2 at() options")
  expect_true(grepl("\\(p25\\) bmi", ma_svg, perl = TRUE), info = "multi_at.svg missing '(p25) bmi' legend")
  expect_true(grepl("\\(p75\\) bmi", ma_svg, perl = TRUE), info = "multi_at.svg missing '(p75) bmi' legend")

  expect_manual_plot_saved(res, "multi_at_con.svg")
  mac_svg <- mp_read_svg(res, "multi_at_con.svg")
  expect_equal(mp_count("<circle ", mac_svg), 6L, info = "multi_at_con.svg should plot 6 agegrp contrasts")
  expect_true(grepl("Contrasts of Pr\\(highbp\\)", mac_svg, perl = TRUE))
})

test_that("marginsplot: controlling dimensions (xdimension, bydimension, xlabel angle)", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "regress bpsystol agegrp##sex##c.bmi",
      "margins agegrp, over(sex) at(bmi=(10(10)60))",
      "marginsplot, xdimension(agegrp)",
      "graph export dim_x.svg, replace",
      "marginsplot, xdimension(agegrp) bydimension(sex)",
      "graph export dim_x_bysex.svg, replace",
      "marginsplot, xdimension(agegrp) bydimension(bmi) xlabel(, angle(45))",
      "graph export dim_x_bybmi.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "dim_x.svg")
  dx_svg <- mp_read_svg(res, "dim_x.svg")
  expect_equal(mp_count("<circle ", dx_svg), 72L, info = "dim_x.svg should plot 6 agegrp x 2 sex x 6 bmi = 72 points")
  expect_gte(mp_count('<path d="M ', dx_svg), 12L)
  expect_true(grepl("Age group", dx_svg, fixed = TRUE))

  expect_manual_plot_saved(res, "dim_x_bysex.svg")
  dxs_svg <- mp_read_svg(res, "dim_x_bysex.svg")
  expect_equal(mp_count("<circle ", dxs_svg), 72L)
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', dxs_svg), 2L)
  expect_true(grepl("Male", dxs_svg, fixed = TRUE))
  expect_true(grepl("Female", dxs_svg, fixed = TRUE))

  expect_manual_plot_saved(res, "dim_x_bybmi.svg")
  dxb_svg <- mp_read_svg(res, "dim_x_bybmi.svg")
  expect_equal(mp_count("<circle ", dxb_svg), 72L)
  expect_gte(mp_count('<rect [^>]*fill="#ffffff"', dxb_svg), 6L)
  expect_true(grepl("rotate\\(-?45", dxb_svg, perl = TRUE), info = "xlabel(, angle(45)) should rotate x-axis tick labels")
})

test_that("marginsplot: pairwise comparisons and horizontal scatter", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "anova bpsystol agegrp##sex",
      "margins agegrp, pwcompare mcompare(bonferroni)",
      "marginsplot",
      "graph export pw_all.svg, replace",
      "marginsplot, horizontal unique xline(0) recast(scatter) yscale(reverse)",
      "graph export pw_horiz.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_pw1\\s+_pw0")

  # Check R-verified pairwise differences (value labels or numeric codes)
  expect_manual_row_approx(res, "^\\s*(?:2 vs 1|30[-–] ?39 vs 20[-–] ?29)\\s+", c(2.9699), tol = 1e-3, label = "pw 2 vs 1")
  expect_manual_row_approx(res, "^\\s*(?:6 vs 1|70\\+ vs 20[-–] ?29)\\s+", c(30.8412), tol = 1e-3, label = "pw 6 vs 1")

  expect_manual_plot_saved(res, "pw_all.svg")
  pwa_svg <- mp_read_svg(res, "pw_all.svg")
  expect_equal(mp_count("<circle ", pwa_svg), 30L, info = "pw_all.svg should plot all 30 ordered pairwise comparisons")
  expect_gte(mp_count('<path d="M ', pwa_svg), 6L)

  expect_manual_plot_saved(res, "pw_horiz.svg")
  pwh_svg <- mp_read_svg(res, "pw_horiz.svg")
  expect_equal(mp_count("<circle ", pwh_svg), 15L, info = "pw_horiz.svg with unique should plot 15 unique comparisons")
  expect_equal(mp_count('<path d="M ', pwh_svg), 0L, info = "recast(scatter) should not emit connected paths")
  expect_true(grepl('data-xline="0"', pwh_svg, fixed = TRUE), info = "pw_horiz.svg missing xline(0)")
  expect_true(grepl("2 vs 1", pwh_svg, fixed = TRUE), info = "pw_horiz.svg missing label '2 vs 1'")
  expect_true(grepl("6 vs 5", pwh_svg, fixed = TRUE), info = "pw_horiz.svg missing label '6 vs 5'")
})

test_that("marginsplot: marginal effects dydx(bmi), subsets i(2/4), and multiple terms", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp sex##agegrp##c.bmi",
      "margins agegrp, dydx(bmi)",
      "marginsplot",
      "graph export ame_bmi.svg, replace",
      "margins agegrp#sex, dydx(bmi)",
      "marginsplot",
      "graph export ame_bmi_sex.svg, replace",
      "margins r.sex@agegrp, dydx(bmi)",
      "anova bpsystol agegrp##sex",
      "margins i(2/4).agegrp",
      "margins agegrp sex",
      "marginsplot, xdimension(agegrp sex) horizontal recast(scatter)",
      "graph export multi_term.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Subsetting i(2/4).agegrp gives levels 2, 3, 4 matching manual p. 9
  expect_manual_row_approx(res, "^\\s*30[-–] ?39\\s+", c(120.2383), tol = 1e-4, label = "i(2/4) 30-39")
  expect_manual_row_approx(res, "^\\s*40[-–] ?49\\s+", c(126.9255), tol = 1e-4, label = "i(2/4) 40-49")
  expect_manual_row_approx(res, "^\\s*50[-–] ?59\\s+", c(135.6820), tol = 1e-4, label = "i(2/4) 50-59")

  expect_manual_plot_saved(res, "ame_bmi.svg")
  ab_svg <- mp_read_svg(res, "ame_bmi.svg")
  expect_equal(mp_count("<circle ", ab_svg), 6L, info = "ame_bmi.svg should plot 6 agegrp AMEs")
  expect_true(grepl("Average marginal effects", ab_svg, fixed = TRUE))
  expect_true(grepl("Effects on Pr\\(highbp\\)", ab_svg, perl = TRUE))

  expect_manual_plot_saved(res, "ame_bmi_sex.svg")
  abs_svg <- mp_read_svg(res, "ame_bmi_sex.svg")
  expect_equal(mp_count("<circle ", abs_svg), 12L, info = "ame_bmi_sex.svg should plot 12 agegrp#sex AMEs")
  expect_gte(mp_count('<path d="M ', abs_svg), 2L)

  expect_manual_plot_saved(res, "multi_term.svg")
  mt_svg <- mp_read_svg(res, "multi_term.svg")
  expect_equal(mp_count("<circle ", mt_svg), 8L, info = "multi_term.svg should plot 6 agegrp + 2 sex = 8 margins")
  expect_equal(mp_count('<path d="M ', mt_svg), 0L, info = "recast(scatter) should have no connected line path")
  expect_true(grepl("asobserved", mt_svg, fixed = TRUE), info = "multi_term.svg should show 'asobserved' labels")
})

test_that("marginsplot: multiple at() options with dydx and atjoint contrast", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp sex##agegrp##c.bmi",
      "margins agegrp, at((mean) _all) at((asobserved) _all)",
      "marginsplot",
      "graph export mat_pred.svg, replace",
      "margins agegrp, at((mean) _all) at((asobserved) _all) dydx(sex)",
      "marginsplot",
      "graph export mat_dydx.svg, replace",
      "margins agegrp, at((mean) _all) at((asobserved) _all) dydx(sex) contrast(atjoint marginswithin) mcompare(bonferroni)",
      "marginsplot, yline(0)",
      "graph export mat_con.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "mat_pred.svg")
  mp1_svg <- mp_read_svg(res, "mat_pred.svg")
  expect_equal(mp_count("<circle ", mp1_svg), 12L)
  expect_true(grepl("\\(mean\\)", mp1_svg, perl = TRUE))
  expect_true(grepl("\\(asobserved\\)", mp1_svg, perl = TRUE))

  expect_manual_plot_saved(res, "mat_dydx.svg")
  mp2_svg <- mp_read_svg(res, "mat_dydx.svg")
  expect_equal(mp_count("<circle ", mp2_svg), 12L)
  expect_true(grepl("Average marginal effects", mp2_svg, fixed = TRUE))

  expect_manual_plot_saved(res, "mat_con.svg")
  mp3_svg <- mp_read_svg(res, "mat_con.svg")
  expect_equal(mp_count("<circle ", mp3_svg), 6L)
  expect_true(grepl('data-yline="0"', mp3_svg, fixed = TRUE))
})

test_that("marginsplot: adding scatterplots of the data with addplot() on auto.dta", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate tons = weight/2000",
      "format tons %6.2f",
      "separate mpg, by(foreign)",
      "regress mpg foreign##c.tons##c.tons",
      "margins, at(tons=(.8(.05)2.4)) over(foreign)",
      "marginsplot, addplot(scatter mpg0 tons || scatter mpg1 tons) recast(line) noci",
      "graph export auto_addplot.svg, replace",
      "margins, at(tons=(.8(.05)2.4)) over(r.for)",
      "marginsplot, yline(0)",
      "graph export auto_contrast.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # R-verified predictions at tons = 0.80 and tons = 2.40
  expect_manual_output_match(res, "32\\.51979|32\\.52")
  expect_manual_output_match(res, "1\\.5574")

  expect_manual_plot_saved(res, "auto_addplot.svg")
  aa_svg <- mp_read_svg(res, "auto_addplot.svg")
  expect_equal(mp_count("<circle ", aa_svg), 74L, info = "addplot should scatter all 74 cars; recast(line) adds no margin circles")
  expect_gte(mp_count('<path d="M ', aa_svg), 2L)
  expect_equal(mp_count_ci_lines(aa_svg), 0L, info = "noci should suppress CI segments")
  expect_true(grepl("Domestic", aa_svg, fixed = TRUE))
  expect_true(grepl("Foreign", aa_svg, fixed = TRUE))

  expect_manual_plot_saved(res, "auto_contrast.svg")
  ac_svg <- mp_read_svg(res, "auto_contrast.svg")
  expect_equal(mp_count("<circle ", ac_svg), 33L, info = "0.80 to 2.40 step 0.05 has 33 contrast points")
  expect_true(grepl('data-yline="0"', ac_svg, fixed = TRUE))
  expect_true(grepl("Contrasts of linear prediction", ac_svg, fixed = TRUE))
})
