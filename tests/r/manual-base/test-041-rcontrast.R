# Stata 19 Base Reference Manual — contrast
# https://www.stata.com/manuals/rcontrast.pdf
#
# Full coverage of runnable offline manual examples:
#   One-way models (cholesterol.dta): regress, margins, contrast, anova, r., ar., p., p(2 3 4).
#   Two-way models (bpchange.dta): anova, margins, r.@, ar.@, ar.#r., main, ar. r., partial (ar.#, #r.)
#   Three-way models (cont3way.dta): all 10 contrast specifications (R oracle verified)
#   Contrast operators (cholesterol.dta): r., rb5., a., ar., g., h., j., p., q.agemidpt, p.agemidpt
#   User-defined contrasts (cholesterol.dta): {race ...}, {race#agegrp ...}, {agegrp ...}
#   Empty cells & ANOVA style (cholesterol2.dta): contrast race, emptycells(reweight), custom contrasts
#   Nested effects (sat.dta): anova score method / class|method /, contrast with | and /
#   Multiple comparisons (cholesterol.dta): g.race & race@agegrp with mcompare(bonferroni)
#   Unbalanced data & weighted operators (cholesterol3.dta): asobserved, gw., custom macro-expanded contrasts
#   Slopes & Chow tests (census3.dta): ANCOVA, r.region#c.medage, west Chow test with overall
#   Beyond linear models (hospital.dta): logit, logistic, chi2 Wald tests, r.hospital@i(1 2).illness, or
#   Multiple equations (jaw.dta): mvreg, equation(), atequations, _eqns, gender#_eqns, gender#r._eqns
#   Stored results with post (cholesterol.dta): r() and e() scalars, macros, and matrices

test_that("contrast: one-way models (cholesterol.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "label list ages",
      "regress chol i.agegrp",
      "margins agegrp",
      "contrast agegrp",
      'display "R_CMD=" r(cmd)',
      'display "R_EST=" r(est_cmd)',
      'display "R_DFR=" r(df_r)',
      'display "R_KT=" r(k_terms)',
      'display "R_LVL=" r(level)',
      'display "R_MM=" r(margin_method)',
      'display "R_F1=" %10.5f el(r(F),1,1)',
      'display "R_DF1=" el(r(df),1,1)',
      'display "R_DF2_1=" el(r(df2),1,1)',
      'display "R_P1=" %10.6f el(r(p),1,1)',
      "anova chol agegrp",
      "contrast r.agegrp",
      'display "RR_BC=" colsof(r(b))',
      'display "RR_VR=" rowsof(r(V))',
      'display "RR_LR=" rowsof(r(L))',
      'display "RR_TR=" rowsof(r(table))',
      'display "RR_TC=" colsof(r(table))',
      'display "RR_B1=" %10.6f el(r(b),1,1)',
      "contrast ar.agegrp",
      "contrast p.agegrp, noeffects",
      "contrast p(2 3 4).agegrp, noeffects"
    ),
    data = c("cholesterol")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # regress & margins
  expect_manual_output_match(res, "F\\(4,\\s*70\\)\\s*=\\s*35\\.02")
  expect_manual_output_match(res, "10(- |–)19\\s+180\\.5198\\s+2\\.666944\\s+67\\.69\\s+0\\.000\\s+175\\.2007\\s+185\\.8388")
  expect_manual_output_match(res, "20(- |–)29\\s+188\\.7233\\s+2\\.666944\\s+70\\.76\\s+0\\.000\\s+183\\.4043\\s+194\\.0424")
  expect_manual_output_match(res, "30(- |–)39\\s+202\\.0608\\s+2\\.666944\\s+75\\.76\\s+0\\.000\\s+196\\.7418\\s+207\\.3799")
  expect_manual_output_match(res, "40(- |–)59\\s+210\\.6704\\s+2\\.666944\\s+78\\.99\\s+0\\.000\\s+205\\.3514\\s+215\\.9895")
  expect_manual_output_match(res, "60(- |–)79\\s+219\\.282\\s+2\\.666944\\s+82\\.22\\s+0\\.000\\s+213\\.9629\\s+224\\.601")

  # contrast agegrp + stored r()
  expect_manual_output_match(res, "agegrp\\s+4\\s+35\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "Denominator\\s+70")
  expect_identical(manual_tag(res, "R_CMD"), "contrast")
  expect_identical(manual_tag(res, "R_EST"), "regress")
  expect_equal(manual_num(res, "R_DFR"), 70)
  expect_equal(manual_num(res, "R_KT"), 1)
  expect_equal(manual_num(res, "R_LVL"), 95)
  expect_identical(manual_tag(res, "R_MM"), "asbalanced")
  expect_equal(manual_num(res, "R_F1"), 35.02, tolerance = 5e-3)
  expect_equal(manual_num(res, "R_DF1"), 4)
  expect_equal(manual_num(res, "R_DF2_1"), 70)
  expect_equal(manual_num(res, "R_P1"), 0.0000, tolerance = 1e-4)

  # anova
  expect_manual_output_match(res, "agegrp\\s+14943\\.4\\s+4\\s+3735\\.8499\\s+35\\.02\\s+0\\.0000")

  # r.agegrp
  expect_manual_output_match(res, "\\(20(- |–)29 vs 10(- |–)19\\)\\s+1\\s+4\\.73\\s+0\\.0330")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 10(- |–)19\\)\\s+1\\s+32\\.62\\s+0\\.0000")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 10(- |–)19\\)\\s+1\\s+63\\.91\\s+0\\.0000")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 10(- |–)19\\)\\s+1\\s+105\\.62\\s+0\\.0000")
  expect_manual_output_match(res, "Joint\\s+4\\s+35\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "\\(20(- |–)29 vs 10(- |–)19\\)\\s+8\\.203575\\s+3\\.771628\\s+\\.6812991\\s+15\\.72585")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 10(- |–)19\\)\\s+21\\.54105\\s+3\\.771628\\s+14\\.01878\\s+29\\.06333")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 10(- |–)19\\)\\s+30\\.15067\\s+3\\.771628\\s+22\\.6284\\s+37\\.67295")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 10(- |–)19\\)\\s+38\\.76221\\s+3\\.771628\\s+31\\.23993\\s+46\\.28448")
  expect_equal(manual_num(res, "RR_BC"), 4)
  expect_equal(manual_num(res, "RR_VR"), 4)
  expect_equal(manual_num(res, "RR_LR"), 4)
  expect_equal(manual_num(res, "RR_TR"), 9)
  expect_equal(manual_num(res, "RR_TC"), 4)
  expect_equal(manual_num(res, "RR_B1"), 8.203575, tolerance = 1e-6)

  # ar.agegrp
  expect_manual_output_match(res, "\\(30(- |–)39 vs 20(- |–)29\\)\\s+1\\s+12\\.51\\s+0\\.0007")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 30(- |–)39\\)\\s+1\\s+5\\.21\\s+0\\.0255")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 40(- |–)59\\)\\s+1\\s+5\\.21\\s+0\\.0255")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 20(- |–)29\\)\\s+13\\.33748\\s+3\\.771628\\s+5\\.815204\\s+20\\.85976")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 30(- |–)39\\)\\s+8\\.60962\\s+3\\.771628\\s+1\\.087345\\s+16\\.1319")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 40(- |–)59\\)\\s+8\\.611533\\s+3\\.771628\\s+1\\.089257\\s+16\\.13381")

  # p.agegrp and p(2 3 4).agegrp
  expect_manual_output_match(res, "\\(linear\\)\\s+1\\s+139\\.11\\s+0\\.0000")
  expect_manual_output_match(res, "\\(quadratic\\)\\s+1\\s+0\\.15\\s+0\\.6962")
  expect_manual_output_match(res, "\\(cubic\\)\\s+1\\s+0\\.37\\s+0\\.5448")
  expect_manual_output_match(res, "\\(quartic\\)\\s+1\\s+0\\.43\\s+0\\.5153")
  expect_manual_output_match(res, "Joint\\s+3\\s+0\\.32\\s+0\\.8129")
})

test_that("contrast: two-way models including partial interactions (bpchange.dta)", {
  res <- run_manual_example(
    c(
      'use "bpchange.dta", clear',
      "label list gender",
      "anova bpchange dose##gender",
      "margins dose#gender",
      "contrast r.gender@dose",
      "contrast ar.dose@gender",
      "contrast ar.dose#r.gender",
      "contrast dose gender",
      "contrast ar.dose r.gender",
      "contrast ar.dose#gender",
      "contrast dose#r.gender"
    ),
    data = c("bpchange")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # anova & margins
  expect_manual_output_match(res, "dose\\s+963\\.48179\\s+2\\s+481\\.7409\\s+223\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "gender\\s+355\\.11882\\s+1\\s+355\\.11882\\s+164\\.85\\s+0\\.0000")
  expect_manual_output_match(res, "dose#gender\\s+93\\.308093\\s+2\\s+46\\.654046\\s+21\\.66\\s+0\\.0000")
  expect_manual_output_match(res, "250#Male\\s+-7\\.35384\\s+\\.6563742\\s+-11\\.20\\s+0\\.000")
  expect_manual_output_match(res, "250#Female\\s+3\\.706567\\s+\\.6563742\\s+5\\.65\\s+0\\.000")
  expect_manual_output_match(res, "500#Male\\s+-13\\.73386\\s+\\.6563742\\s+-20\\.92\\s+0\\.000")
  expect_manual_output_match(res, "500#Female\\s+-6\\.584167\\s+\\.6563742\\s+-10\\.03\\s+0\\.000")
  expect_manual_output_match(res, "750#Male\\s+-16\\.82108\\s+\\.6563742\\s+-25\\.63\\s+0\\.000")
  expect_manual_output_match(res, "750#Female\\s+-14\\.38795\\s+\\.6563742\\s+-21\\.92\\s+0\\.000")

  # r.gender@dose
  expect_manual_output_match(res, "\\(Female vs Male\\) 250\\s+1\\s+141\\.97\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\) 500\\s+1\\s+59\\.33\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\) 750\\s+1\\s+6\\.87\\s+0\\.0150")
  expect_manual_output_match(res, "Joint\\s+3\\s+69\\.39\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\) 250\\s+11\\.06041\\s+\\.9282533\\s+9\\.144586\\s+12\\.97623")
  expect_manual_output_match(res, "\\(Female vs Male\\) 500\\s+7\\.149691\\s+\\.9282533\\s+5\\.23387\\s+9\\.065512")
  expect_manual_output_match(res, "\\(Female vs Male\\) 750\\s+2\\.433124\\s+\\.9282533\\s+\\.5173031\\s+4\\.348944")

  # ar.dose@gender
  expect_manual_output_match(res, "\\(500 vs 250\\) Male\\s+1\\s+47\\.24\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\) Female\\s+1\\s+122\\.90\\s+0\\.0000")
  expect_manual_output_match(res, "\\(750 vs 500\\) Male\\s+1\\s+11\\.06\\s+0\\.0028")
  expect_manual_output_match(res, "\\(750 vs 500\\) Female\\s+1\\s+70\\.68\\s+0\\.0000")
  expect_manual_output_match(res, "Joint\\s+4\\s+122\\.65\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\) Male\\s+-6\\.380018\\s+\\.9282533\\s+-8\\.295839\\s+-4\\.464198")
  expect_manual_output_match(res, "\\(500 vs 250\\) Female\\s+-10\\.29073\\s+\\.9282533\\s+-12\\.20655\\s+-8\\.374914")
  expect_manual_output_match(res, "\\(750 vs 500\\) Male\\s+-3\\.087217\\s+\\.9282533\\s+-5\\.003038\\s+-1\\.171396")
  expect_manual_output_match(res, "\\(750 vs 500\\) Female\\s+-7\\.803784\\s+\\.9282533\\s+-9\\.719605\\s+-5\\.887963")

  # ar.dose#r.gender
  expect_manual_output_match(res, "\\(500 vs 250\\) \\(Female vs Male\\)\\s+1\\s+8\\.87\\s+0\\.0065")
  expect_manual_output_match(res, "\\(750 vs 500\\) \\(Female vs Male\\)\\s+1\\s+12\\.91\\s+0\\.0015")
  expect_manual_output_match(res, "Joint\\s+2\\s+21\\.66\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+-3\\.910716\\s+1\\.312748\\s+-6\\.620095\\s+-1\\.201336")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+-4\\.716567\\s+1\\.312748\\s+-7\\.425947\\s+-2\\.007187")

  # main effects and decomposed main effects
  expect_manual_output_match(res, "dose\\s+2\\s+223\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "gender\\s+1\\s+164\\.85\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\)\\s+1\\s+161\\.27\\s+0\\.0000")
  expect_manual_output_match(res, "\\(750 vs 500\\)\\s+1\\s+68\\.83\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\)\\s+-8\\.335376\\s+\\.6563742\\s+-9\\.690066\\s+-6\\.980687")
  expect_manual_output_match(res, "\\(750 vs 500\\)\\s+-5\\.4455\\s+\\.6563742\\s+-6\\.80019\\s+-4\\.090811")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+6\\.881074\\s+\\.5359273\\s+5\\.774974\\s+7\\.987173")

  # partial interactions (ar.dose#gender, dose#r.gender)
  expect_manual_output_match(res, "\\(500 vs 250\\) \\(joint\\)\\s+1\\s+8\\.87\\s+0\\.0065")
  expect_manual_output_match(res, "\\(750 vs 500\\) \\(joint\\)\\s+1\\s+12\\.91\\s+0\\.0015")
  expect_manual_output_match(res, "dose#gender\\s+2\\s+21\\.66\\s+0\\.0000")
})

test_that("contrast: three-way model (cont3way.dta, R oracle verified)", {
  d <- haven::read_dta(manual_data_path("cont3way"))
  d$race <- factor(as.numeric(d$race))
  d$sex <- factor(as.numeric(d$sex))
  d$group <- factor(as.numeric(d$group))
  fit <- lm(as.numeric(y) ~ race * sex * group, data = d)
  a <- anova(fit)

  res <- run_manual_example(
    c(
      'use "cont3way.dta", clear',
      "anova y race##sex##group",
      "contrast race@sex#group",
      'display "T1_NC=" colsof(r(F))',
      'display "T1_DF2=" el(r(df2),1,1)',
      "contrast r.race@sex#group",
      'display "T2_BC=" colsof(r(b))',
      "contrast race#sex#group",
      'display "T3_F=" %10.6f el(r(F),1,1)',
      'display "T3_DF=" el(r(df),1,1)',
      "contrast race#sex",
      'display "T4_F=" %10.6f el(r(F),1,1)',
      'display "T4_DF=" el(r(df),1,1)',
      "contrast r.race#r.sex",
      'display "T5_BC=" colsof(r(b))',
      "contrast race#sex@group",
      'display "T6_NC=" colsof(r(F))',
      "contrast race sex group",
      'display "T7_F1=" %10.6f el(r(F),1,1)',
      'display "T7_F2=" %10.6f el(r(F),1,2)',
      'display "T7_F3=" %10.6f el(r(F),1,3)',
      "contrast r.race r.sex r.group",
      'display "T8_BC=" colsof(r(b))',
      "contrast r.race#group",
      'display "T9_NC=" colsof(r(F))',
      "contrast r.race#sex#group",
      'display "T10_NC=" colsof(r(F))'
    ),
    data = c("cont3way")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "T1_DF2"), 456)
  expect_equal(manual_num(res, "T2_BC"), 18)
  expect_equal(manual_num(res, "T3_F"), a$`F value`[7], tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_DF"), 6)
  expect_equal(manual_num(res, "T4_F"), a$`F value`[4], tolerance = 1e-4)
  expect_equal(manual_num(res, "T4_DF"), 3)
  expect_equal(manual_num(res, "T5_BC"), 3)
  expect_equal(manual_num(res, "T6_NC"), 4)
  expect_equal(manual_num(res, "T7_F1"), a$`F value`[1], tolerance = 1e-4)
  expect_equal(manual_num(res, "T7_F2"), a$`F value`[2], tolerance = 1e-4)
  expect_equal(manual_num(res, "T7_F3"), a$`F value`[3], tolerance = 1e-4)
  expect_equal(manual_num(res, "T8_BC"), 6)
  expect_equal(manual_num(res, "T9_NC"), 4)
  expect_equal(manual_num(res, "T10_NC"), 4)
})

test_that("contrast: all unweighted contrast operators rb5., a., ar., g., h., j., p., q. (cholesterol.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "anova chol agegrp",
      "contrast rb5.agegrp, nowald",
      "contrast a.agegrp",
      "contrast ar.agegrp",
      "contrast g.agegrp",
      "contrast h.agegrp",
      "contrast j.agegrp",
      "anova chol agemidpt",
      "contrast q.agemidpt, noeffects",
      "contrast p.agemidpt, noeffects"
    ),
    data = c("cholesterol")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # rb5.agegrp, nowald
  expect_manual_output_match(res, "\\(10(- |–)19 vs 60(- |–)79\\)\\s+-38\\.76221\\s+3\\.771628\\s+-46\\.28448\\s+-31\\.23993")
  expect_manual_output_match(res, "\\(20(- |–)29 vs 60(- |–)79\\)\\s+-30\\.55863\\s+3\\.771628\\s+-38\\.08091\\s+-23\\.03636")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 60(- |–)79\\)\\s+-17\\.22115\\s+3\\.771628\\s+-24\\.74343\\s+-9\\.698877")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 60(- |–)79\\)\\s+-8\\.611533\\s+3\\.771628\\s+-16\\.13381\\s+-1\\.089257")

  # a.agegrp
  expect_manual_output_match(res, "\\(10(- |–)19 vs 20(- |–)29\\)\\s+1\\s+4\\.73\\s+0\\.0330")
  expect_manual_output_match(res, "\\(20(- |–)29 vs 30(- |–)39\\)\\s+1\\s+12\\.51\\s+0\\.0007")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 40(- |–)59\\)\\s+1\\s+5\\.21\\s+0\\.0255")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 60(- |–)79\\)\\s+1\\s+5\\.21\\s+0\\.0255")
  expect_manual_output_match(res, "\\(10(- |–)19 vs 20(- |–)29\\)\\s+-8\\.203575\\s+3\\.771628\\s+-15\\.72585\\s+-\\.6812991")
  expect_manual_output_match(res, "\\(20(- |–)29 vs 30(- |–)39\\)\\s+-13\\.33748\\s+3\\.771628\\s+-20\\.85976\\s+-5\\.815204")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 40(- |–)59\\)\\s+-8\\.60962\\s+3\\.771628\\s+-16\\.1319\\s+-1\\.087345")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 60(- |–)79\\)\\s+-8\\.611533\\s+3\\.771628\\s+-16\\.13381\\s+-1\\.089257")

  # g.agegrp
  expect_manual_output_match(res, "\\(10(- |–)19 vs mean\\)\\s+1\\s+68\\.42\\s+0\\.0000")
  expect_manual_output_match(res, "\\(20(- |–)29 vs mean\\)\\s+1\\s+23\\.36\\s+0\\.0000")
  expect_manual_output_match(res, "\\(30(- |–)39 vs mean\\)\\s+1\\s+0\\.58\\s+0\\.4506")
  expect_manual_output_match(res, "\\(40(- |–)59 vs mean\\)\\s+1\\s+19\\.08\\s+0\\.0000")
  expect_manual_output_match(res, "\\(60(- |–)79 vs mean\\)\\s+1\\s+63\\.65\\s+0\\.0000")
  expect_manual_output_match(res, "\\(10(- |–)19 vs mean\\)\\s+-19\\.7315\\s+2\\.385387\\s+-24\\.48901\\s+-14\\.974")
  expect_manual_output_match(res, "\\(20(- |–)29 vs mean\\)\\s+-11\\.52793\\s+2\\.385387\\s+-16\\.28543\\s+-6\\.770423")
  expect_manual_output_match(res, "\\(30(- |–)39 vs mean\\)\\s+1\\.809552\\s+2\\.385387\\s+-2\\.947953\\s+6\\.567057")
  expect_manual_output_match(res, "\\(40(- |–)59 vs mean\\)\\s+10\\.41917\\s+2\\.385387\\s+5\\.661668\\s+15\\.17668")
  expect_manual_output_match(res, "\\(60(- |–)79 vs mean\\)\\s+19\\.0307\\s+2\\.385387\\s+14\\.2732\\s+23\\.78821")

  # h.agegrp
  expect_manual_output_match(res, "\\(10(- |–)19 vs >10(- |–)19\\)\\s+1\\s+68\\.42\\s+0\\.0000")
  expect_manual_output_match(res, "\\(20(- |–)29 vs >20(- |–)29\\)\\s+1\\s+50\\.79\\s+0\\.0000")
  expect_manual_output_match(res, "\\(30(- |–)39 vs >30(- |–)39\\)\\s+1\\s+15\\.63\\s+0\\.0002")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 60(- |–)79\\)\\s+1\\s+5\\.21\\s+0\\.0255")
  expect_manual_output_match(res, "\\(10(- |–)19 vs >10(- |–)19\\)\\s+-24\\.66438\\s+2\\.981734\\s+-30\\.61126\\s+-18\\.7175")
  expect_manual_output_match(res, "\\(20(- |–)29 vs >20(- |–)29\\)\\s+-21\\.94774\\s+3\\.079522\\s+-28\\.08965\\s+-15\\.80583")
  expect_manual_output_match(res, "\\(30(- |–)39 vs >30(- |–)39\\)\\s+-12\\.91539\\s+3\\.266326\\s+-19\\.42987\\s+-6\\.400905")

  # j.agegrp
  expect_manual_output_match(res, "\\(30(- |–)39 vs <30(- |–)39\\)\\s+1\\s+28\\.51\\s+0\\.0000")
  expect_manual_output_match(res, "\\(40(- |–)59 vs <40(- |–)59\\)\\s+1\\s+43\\.18\\s+0\\.0000")
  expect_manual_output_match(res, "\\(60(- |–)79 vs <60(- |–)79\\)\\s+1\\s+63\\.65\\s+0\\.0000")
  expect_manual_output_match(res, "\\(30(- |–)39 vs <30(- |–)39\\)\\s+17\\.43927\\s+3\\.266326\\s+10\\.92479\\s+23\\.95375")
  expect_manual_output_match(res, "\\(40(- |–)59 vs <40(- |–)59\\)\\s+20\\.2358\\s+3\\.079522\\s+14\\.09389\\s+26\\.37771")
  expect_manual_output_match(res, "\\(60(- |–)79 vs <60(- |–)79\\)\\s+23\\.78838\\s+2\\.981734\\s+17\\.8415\\s+29\\.73526")

  # agemidpt: q. (equal spacing) vs p. (midpoint values)
  expect_manual_output_match(res, "agemidpt\\s+14943\\.4\\s+4\\s+3735\\.8499\\s+35\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "\\(linear\\)\\s+1\\s+133\\.45\\s+0\\.0000")
  expect_manual_output_match(res, "\\(quadratic\\)\\s+1\\s+5\\.40\\s+0\\.0230")
  expect_manual_output_match(res, "\\(cubic\\)\\s+1\\s+0\\.05\\s+0\\.8198")
  expect_manual_output_match(res, "\\(quartic\\)\\s+1\\s+1\\.16\\s+0\\.2850")
})

test_that("contrast: user-defined contrasts (cholesterol.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "label list race",
      "anova chol race",
      "margins race",
      "contrast {race -1 1 0} {race -1 0 1}",
      "anova chol race##agegrp",
      "contrast {race -1 1 0} {race -1 0 1}",
      "margins race#agegrp",
      "contrast {race#agegrp -1 -1 -1 -1 -1 1 1 1 1 1} {race#agegrp -1 -1 -1 -1 -1 0 0 0 0 0 1 1 1 1 1}, noeffects",
      "contrast {race#agegrp -0.2 -0.2 -0.2 -0.2 -0.2 0.2 0.2 0.2 0.2 0.2} {race#agegrp -0.2 -0.2 -0.2 -0.2 -0.2 0 0 0 0 0 0.2 0.2 0.2 0.2 0.2}",
      "contrast r.race, noeffects",
      "contrast {agegrp 0 -0.5 -0.5 0.5 0.5}"
    ),
    data = c("cholesterol")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # one-way race
  expect_manual_output_match(res, "race\\s+669\\.27823\\s+2\\s+334\\.63912\\s+1\\.11\\s+0\\.3357")
  expect_manual_output_match(res, "Black\\s+204\\.4279\\s+3\\.475497\\s+58\\.82\\s+0\\.000")
  expect_manual_output_match(res, "White\\s+197\\.6132\\s+3\\.475497\\s+56\\.86\\s+0\\.000")
  expect_manual_output_match(res, "Other\\s+198\\.7127\\s+3\\.475497\\s+57\\.18\\s+0\\.000")
  expect_manual_output_match(res, "\\(1\\)\\s+1\\s+1\\.92\\s+0\\.1699")
  expect_manual_output_match(res, "\\(2\\)\\s+1\\s+1\\.35\\s+0\\.2488")
  expect_manual_output_match(res, "\\(1\\)\\s+-6\\.814717\\s+4\\.915095\\s+-16\\.61278\\s+2\\.983345")
  expect_manual_output_match(res, "\\(2\\)\\s+-5\\.715261\\s+4\\.915095\\s+-15\\.51332\\s+4\\.082801")

  # two-way race##agegrp
  expect_manual_output_match(res, "race\\s+669\\.27823\\s+2\\s+334\\.63912\\s+3\\.62\\s+0\\.0329")
  expect_manual_output_match(res, "agegrp\\s+14943\\.4\\s+4\\s+3735\\.8499\\s+40\\.39\\s+0\\.0000")
  expect_manual_output_match(res, "race#agegrp\\s+1248\\.7601\\s+8\\s+156\\.09501\\s+1\\.69\\s+0\\.1201")
  expect_manual_output_match(res, "\\(1\\)\\s+1\\s+6\\.28\\s+0\\.0150")
  expect_manual_output_match(res, "\\(2\\)\\s+1\\s+4\\.41\\s+0\\.0399")
  expect_manual_output_match(res, "\\(1\\)\\s+-6\\.814717\\s+2\\.720339\\s+-12\\.2562\\s+-1\\.37323")
  expect_manual_output_match(res, "\\(2\\)\\s+-5\\.715261\\s+2\\.720339\\s+-11\\.15675\\s+-\\.2737739")

  # cell means sample rows
  expect_manual_output_match(res, "Black#10(- |–)19\\s+179\\.2309\\s+4\\.301233\\s+41\\.67\\s+0\\.000")
  expect_manual_output_match(res, "Other#60(- |–)79\\s+225\\.118\\s+4\\.301233\\s+52\\.34\\s+0\\.000")

  # custom interaction contrasts & r.race
  expect_manual_output_match(res, "\\(1\\) \\(1\\)\\s+1\\s+6\\.28\\s+0\\.0150")
  expect_manual_output_match(res, "\\(2\\) \\(2\\)\\s+1\\s+4\\.41\\s+0\\.0399")
  expect_manual_output_match(res, "\\(White vs Black\\)\\s+1\\s+6\\.28\\s+0\\.0150")
  expect_manual_output_match(res, "\\(Other vs Black\\)\\s+1\\s+4\\.41\\s+0\\.0399")
  expect_manual_output_match(res, "Joint\\s+2\\s+3\\.62\\s+0\\.0329")

  # custom agegrp contrast
  expect_manual_output_match(res, "agegrp\\s+1\\s+62\\.19\\s+0\\.0000")
  expect_manual_output_match(res, "\\(1\\)\\s+19\\.58413\\s+2\\.483318\\s+14\\.61675\\s+24\\.5515")
})

test_that("contrast: empty cells and ANOVA-style custom contrasts (cholesterol2.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol2.dta", clear',
      "label list",
      "regress chol race##agegrp",
      "contrast race",
      "contrast race, emptycells(reweight)",
      "contrast {race#agegrp -4 -4 -4 -4 -4 5 0 5 5 5} {race#agegrp -1 -1 -1 -1 -1 0 0 0 0 0 1 1 1 1 1}, noeffects",
      "anova chol race##agegrp",
      "contrast {race#agegrp -1 -1 -1 -1 -1 0 0 0 0 0 1 1 1 1 1} {race#agegrp 1 0 1 1 1 -2 0 -2 -2 -2 1 0 1 1 1}, noeffects"
    ),
    data = c("cholesterol2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(13,\\s*56\\)\\s*=\\s*13\\.51")
  expect_manual_output_match(res, "race\\s+\\(not testable\\)")
  expect_manual_output_match(res, "Empty cells:\\s+reweight")
  expect_manual_output_match(res, "race\\s+2\\s+3\\.17\\s+0\\.0498")
  expect_manual_output_match(res, "\\(1\\) \\(1\\)\\s+1\\s+1\\.06\\s+0\\.3080")
  expect_manual_output_match(res, "\\(2\\) \\(2\\)\\s+1\\s+2\\.37\\s+0\\.1291")
  expect_manual_output_match(res, "Joint\\s+2\\s+3\\.17\\s+0\\.0498")
  expect_manual_output_match(res, "race\\s+305\\.49046\\s+2\\s+152\\.74523\\s+1\\.70\\s+0\\.1914")
  expect_manual_output_match(res, "\\(1\\) \\(1\\)\\s+1\\s+2\\.37\\s+0\\.1291")
  expect_manual_output_match(res, "\\(2\\) \\(2\\)\\s+1\\s+1\\.03\\s+0\\.3138")
  expect_manual_output_match(res, "Joint\\s+2\\s+1\\.70\\s+0\\.1914")
})

test_that("contrast: nested effects with | and / error terms (sat.dta)", {
  res <- run_manual_example(
    c(
      'use "sat.dta", clear',
      "tabulate class method",
      "anova score method / class|method /",
      "contrast method class|method",
      "contrast method class|method, emptycells(reweight)",
      "contrast method / class|method /, emptycells(reweight)"
    ),
    data = c("sat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "method\\s+905872\\s+4\\s+226468\\s+30\\.42\\s+0\\.0000")
  expect_manual_output_match(res, "class\\|method\\s+74440\\s+10\\s+7444\\s+1\\.44\\s+0\\.1845")
  expect_manual_output_match(res, "method\\s+\\(not testable\\)")
  expect_manual_output_match(res, "1\\s+2\\s+2\\.80\\s+0\\.0687")
  expect_manual_output_match(res, "2\\s+2\\s+0\\.91\\s+0\\.4089")
  expect_manual_output_match(res, "3\\s+2\\s+1\\.10\\s+0\\.3390")
  expect_manual_output_match(res, "4\\s+2\\s+0\\.22\\s+0\\.8025")
  expect_manual_output_match(res, "5\\s+2\\s+2\\.18\\s+0\\.1221")
  expect_manual_output_match(res, "Joint\\s+10\\s+1\\.44\\s+0\\.1845")
  expect_manual_output_match(res, "method\\s+4\\s+43\\.87\\s+0\\.0000")
  expect_manual_output_match(res, "method\\s+4\\s+30\\.42\\s+0\\.0000")
  expect_manual_output_match(res, "class\\|method\\s+10\\s+\\(denominator\\)")
})

test_that("contrast: multiple comparisons with mcompare(bonferroni) (cholesterol.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "anova chol race##agegrp",
      "contrast g.race, mcompare(bonferroni)",
      "contrast race@agegrp, mcompare(bonferroni)"
    ),
    data = c("cholesterol")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # g.race, mcompare(bonferroni)
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+1\\s+7\\.07\\s+0\\.0100\\s+0\\.0301")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+1\\s+2\\.82\\s+0\\.0982\\s+0\\.2947")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+1\\s+0\\.96\\s+0\\.3312\\s+0\\.9936")
  expect_manual_output_match(res, "race\\s+3")
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+4\\.17666\\s+1\\.570588\\s+\\.3083743\\s+8\\.044945")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+-2\\.638058\\s+1\\.570588\\s+-6\\.506343\\s+1\\.230227")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+-1\\.538602\\s+1\\.570588\\s+-5\\.406887\\s+2\\.329684")

  # race@agegrp, mcompare(bonferroni)
  expect_manual_output_match(res, "10(- |–)19\\s+2\\s+1\\.37\\s+0\\.2620")
  expect_manual_output_match(res, "20(- |–)29\\s+2\\s+2\\.44\\s+0\\.0958")
  expect_manual_output_match(res, "30(- |–)39\\s+2\\s+3\\.12\\s+0\\.0512")
  expect_manual_output_match(res, "40(- |–)59\\s+2\\s+0\\.53\\s+0\\.5889")
  expect_manual_output_match(res, "60(- |–)79\\s+2\\s+2\\.90\\s+0\\.0628")
  expect_manual_output_match(res, "Joint\\s+10\\s+2\\.07\\s+0\\.0409")
  expect_manual_output_match(res, "race@agegrp\\s+10")
  expect_manual_output_match(res, "\\(White vs base\\) 10(- |–)19\\s+6\\.841855\\s+6\\.082862\\s+-10\\.88697\\s+24\\.57068")
  expect_manual_output_match(res, "\\(Other vs base\\) 60(- |–)79\\s+3\\.453375\\s+6\\.082862\\s+-14\\.27545\\s+21\\.1822")
})

test_that("contrast: unbalanced data, asobserved, and weighted operator gw. (cholesterol3.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol3.dta", clear',
      "tab race agegrp",
      "anova chol race##agegrp",
      "contrast r.race",
      "contrast r.race, asobserved",
      "contrast {race#agegrp -`=8/67' -`=17/67' -`=18/67' -`=13/67' -`=11/67' `=8/67' `=17/67' `=18/67' `=13/67' `=11/67'} {race#agegrp -`=8/67' -`=17/67' -`=18/67' -`=13/67' -`=11/67' 0 0 0 0 0 `=8/67' `=17/67' `=18/67' `=13/67' `=11/67'}",
      "contrast gw.race",
      "contrast {race `=49/67' -`=24/67' -`=25/67'} {race -`=18/67' `=43/67' -`=25/67'} {race -`=18/67' -`=24/67' `=42/67'}",
      "contrast gw.race, asobserved wald ci",
      "contrast {race#agegrp `=49/67*8/67' `=49/67*17/67' `=49/67*18/67' `=49/67*13/67' `=49/67*11/67' -`=24/67*8/67' -`=24/67*17/67' -`=24/67*18/67' -`=24/67*13/67' -`=24/67*11/67' -`=25/67*8/67' -`=25/67*17/67' -`=25/67*18/67' -`=25/67*13/67' -`=25/67*11/67'}, nowald"
    ),
    data = c("cholesterol3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Balanced r.race
  expect_manual_output_match(res, "\\(White vs Black\\)\\s+1\\s+3\\.28\\s+0\\.0757")
  expect_manual_output_match(res, "\\(Other vs Black\\)\\s+1\\s+1\\.50\\s+0\\.2263")
  expect_manual_output_match(res, "\\(White vs Black\\)\\s+-5\\.324254\\s+2\\.93778\\s+-11\\.21934\\s+\\.5708338")
  expect_manual_output_match(res, "\\(Other vs Black\\)\\s+-3\\.596867\\s+2\\.93778\\s+-9\\.491955\\s+2\\.298221")

  # Asobserved r.race
  expect_manual_output_match(res, "Margins:\\s+asobserved")
  expect_manual_output_match(res, "\\(White vs Black\\)\\s+1\\s+7\\.25\\s+0\\.0095")
  expect_manual_output_match(res, "\\(Other vs Black\\)\\s+1\\s+3\\.89\\s+0\\.0538")
  expect_manual_output_match(res, "Joint\\s+2\\s+3\\.74\\s+0\\.0304")
  expect_manual_output_match(res, "\\(White vs Black\\)\\s+-7\\.232433\\s+2\\.686089\\s+-12\\.62246\\s+-1\\.842402")
  expect_manual_output_match(res, "\\(Other vs Black\\)\\s+-5\\.231198\\s+2\\.651203\\s+-10\\.55123\\s+\\.0888295")

  # gw.race (balanced)
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+1\\s+2\\.78\\s+0\\.1014")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+1\\s+2\\.06\\s+0\\.1573")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+1\\s+0\\.06\\s+0\\.8068")
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+3\\.24931\\s+1\\.948468\\s+-\\.6605779\\s+7\\.159198")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+-2\\.074944\\s+1\\.44618\\s+-4\\.976915\\s+\\.8270276")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+-\\.347557\\s+1\\.414182\\s+-3\\.18532\\s+2\\.490206")

  # gw.race (asobserved)
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+1\\s+6\\.81\\s+0\\.0118")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+1\\s+3\\.74\\s+0\\.0587")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+1\\s+0\\.26\\s+0\\.6099")
  expect_manual_output_match(res, "\\(Black vs mean\\)\\s+4\\.542662\\s+1\\.740331\\s+1\\.050432\\s+8\\.034891")
  expect_manual_output_match(res, "\\(White vs mean\\)\\s+-2\\.689771\\s+1\\.39142\\s+-5\\.481859\\s+\\.1023172")
  expect_manual_output_match(res, "\\(Other vs mean\\)\\s+-\\.6885363\\s+1\\.341261\\s+-3\\.379973\\s+2\\.002901")
  expect_manual_output_match(res, "\\(1\\) \\(1\\)\\s+4\\.542662\\s+1\\.740331\\s+1\\.050432\\s+8\\.034891")
})

test_that("contrast: factor effects on slopes and Chow test (census3.dta)", {
  res <- run_manual_example(
    c(
      'use "census3.dta", clear',
      "label list cenreg",
      "anova brate i.region c.medage",
      "regress brate i.region c.medage",
      "contrast r.region",
      "anova brate region##c.medage",
      "contrast r.region",
      "contrast r.region#c.medage",
      "regress brate region##c.medage",
      "generate west = inlist(division, 4, 7, 8, 9)",
      "regress brate i.west##c.medage i.west##c.mrgrate",
      "contrast west west#c.medage west#c.mrgrate, overall"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # ANCOVA no interaction
  expect_manual_output_match(res, "region\\s+2197\\.7545\\s+3\\s+732\\.58484\\s+4\\.50\\s+0\\.0076")
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+1\\s+2\\.24\\s+0\\.1417")
  expect_manual_output_match(res, "\\(South vs NE\\)\\s+1\\s+0\\.78\\s+0\\.3805")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+1\\s+10\\.33\\s+0\\.0024")
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+9\\.061063\\s+6\\.057484\\s+-3\\.139337\\s+21\\.26146")
  expect_manual_output_match(res, "\\(South vs NE\\)\\s+5\\.06991\\s+5\\.72396\\s+-6\\.458738\\s+16\\.59856")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+21\\.71328\\s+6\\.755616\\s+8\\.106774\\s+35\\.31979")

  # ANCOVA with interaction (intercept and slope contrasts)
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+1\\s+0\\.09\\s+0\\.7691")
  expect_manual_output_match(res, "\\(South vs NE\\)\\s+1\\s+0\\.01\\s+0\\.9389")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+1\\s+8\\.50\\s+0\\.0057")
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+-49\\.38396\\s+167\\.1281\\s+-386\\.6622\\s+287\\.8942")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+343\\.0024\\s+117\\.6547\\s+105\\.5656\\s+580\\.4393")
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+1\\s+0\\.16\\s+0\\.6917")
  expect_manual_output_match(res, "\\(South vs NE\\)\\s+1\\s+0\\.03\\s+0\\.8558")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+1\\s+8\\.18\\s+0\\.0066")
  expect_manual_output_match(res, "\\(NCentral vs NE\\)\\s+2\\.208539\\s+5\\.530981\\s+-8\\.953432\\s+13\\.37051")
  expect_manual_output_match(res, "\\(South vs NE\\)\\s+\\.6928008\\s+3\\.788735\\s+-6\\.953175\\s+8\\.338777")
  expect_manual_output_match(res, "\\(West vs NE\\)\\s+-10\\.94649\\s+3\\.827357\\s+-18\\.67041\\s+-3\\.22257")

  # Chow test with overall
  expect_manual_output_match(res, "west\\s+1\\s+31\\.18\\s+0\\.0000")
  expect_manual_output_match(res, "west#c\\.medage\\s+1\\s+29\\.92\\s+0\\.0000")
  expect_manual_output_match(res, "west#c\\.mrgrate\\s+1\\s+1\\.54\\s+0\\.2213")
  expect_manual_output_match(res, "Overall\\s+3\\s+22\\.82\\s+0\\.0000")
  expect_manual_output_match(res, "Denominator\\s+44")
})

test_that("contrast: beyond linear models logit and logistic (hospital.dta)", {
  res <- run_manual_example(
    c(
      'use "hospital.dta", clear',
      "logit satisfied i.hospital",
      "contrast r.hospital",
      'display "LG_CHI2=" %10.5f el(r(chi2),1,1)',
      "label list illness",
      "logistic satisfied hospital##illness",
      "contrast hospital##illness",
      "contrast r.hospital@i(1 2).illness, nowald",
      "contrast r.hospital@i(1 2).illness, nowald or"
    ),
    data = c("hospital")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # logit + contrast r.hospital
  expect_manual_output_match(res, "\\(2 vs 1\\)\\s+1\\s+6\\.27\\s+0\\.0123")
  expect_manual_output_match(res, "\\(3 vs 1\\)\\s+1\\s+10\\.96\\s+0\\.0009")
  expect_manual_output_match(res, "Joint\\s+2\\s+12\\.55\\s+0\\.0019")
  # 1e-7 last-digit rounding on UL (.9534653 vs manual .9534654) verified against R glm().
  expect_manual_row_approx(
    res,
    "^\\s*\\(2 vs 1\\)\\s+",
    c(0.5348129, 0.2136021, 0.1161604, 0.9534654),
    tol = c(1e-6, 1e-6, 1e-6, 1e-6),
    label = "logit 2 vs 1"
  )
  expect_manual_output_match(res, "\\(3 vs 1\\)\\s+\\.7354519\\s+\\.2221929\\s+\\.2999618\\s+1\\.170942")
  expect_equal(manual_num(res, "LG_CHI2"), 6.2686, tolerance = 5e-3)

  # logistic two-way
  expect_manual_output_match(res, "LR chi2\\(14\\)\\s*=\\s*38\\.51")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-374\\.46865")
  expect_manual_output_match(res, "hospital\\s+2\\s+14\\.92\\s+0\\.0006")
  expect_manual_output_match(res, "illness\\s+4\\s+4\\.09\\s+0\\.3937")
  expect_manual_output_match(res, "hospital#illness\\s+8\\s+20\\.45\\s+0\\.0088")

  # simple effects log odds
  expect_manual_output_match(res, "\\(2 vs 1\\) Heart attack\\s+\\.2041611\\s+\\.4477942\\s+-\\.6734995\\s+1\\.081822")
  expect_manual_output_match(res, "\\(2 vs 1\\) Stroke\\s+1\\.093722\\s+\\.5721288\\s+-\\.0276296\\s+2\\.215074")
  expect_manual_output_match(res, "\\(3 vs 1\\) Heart attack\\s+\\.5371429\\s+\\.4710983\\s+-\\.3861928\\s+1\\.460479")
  expect_manual_output_match(res, "\\(3 vs 1\\) Stroke\\s+-\\.0759859\\s+\\.4662325\\s+-\\.9897847\\s+\\.8378129")

  # simple effects odds ratios
  expect_manual_output_match(res, "Odds ratio\\s+Std\\. err\\.")
  expect_manual_output_match(res, "\\(2 vs 1\\) Heart attack\\s+1\\.226496\\s+\\.5492177\\s+\\.509921\\s+2\\.950049")
  expect_manual_output_match(res, "\\(2 vs 1\\) Stroke\\s+2\\.985366\\s+1\\.708014\\s+\\.9727486\\s+9\\.162089")
  expect_manual_output_match(res, "\\(3 vs 1\\) Heart attack\\s+1\\.711111\\s+\\.8061016\\s+\\.6796395\\s+4\\.308021")
  expect_manual_output_match(res, "\\(3 vs 1\\) Stroke\\s+\\.9268293\\s+\\.4321179\\s+\\.3716567\\s+2\\.311306")
})

test_that("contrast: multiple equations mvreg and _eqns (jaw.dta)", {
  res <- run_manual_example(
    c(
      'use "jaw.dta", clear',
      "mvreg y1 y2 y3 = gender##fracture, vsquish nofvlabel",
      "contrast gender##fracture",
      "contrast gender##fracture, equation(y2)",
      "contrast gender##fracture, equation(#3)",
      "contrast gender##fracture, atequations vsquish",
      "contrast _eqns",
      "contrast gender#_eqns",
      "contrast gender#r._eqns"
    ),
    data = c("jaw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # y1
  expect_manual_output_match(res, "gender\\s+1\\s+2\\.16\\s+0\\.1569")
  expect_manual_output_match(res, "fracture\\s+2\\s+2\\.74\\s+0\\.0880")
  expect_manual_output_match(res, "gender#fracture\\s+2\\s+1\\.69\\s+0\\.2085")
  # y2
  expect_manual_output_match(res, "gender\\s+1\\s+5\\.41\\s+0\\.0301")
  expect_manual_output_match(res, "fracture\\s+2\\s+7\\.97\\s+0\\.0027")
  expect_manual_output_match(res, "gender#fracture\\s+2\\s+5\\.97\\s+0\\.0088")
  # y3
  expect_manual_output_match(res, "gender\\s+1\\s+2\\.23\\s+0\\.1502")
  expect_manual_output_match(res, "fracture\\s+2\\s+6\\.36\\s+0\\.0069")
  expect_manual_output_match(res, "gender#fracture\\s+2\\s+6\\.66\\s+0\\.0058")
  # _eqns
  expect_manual_output_match(res, "_eqns\\s+2\\s+49\\.19\\s+0\\.0000")
  expect_manual_output_match(res, "gender#_eqns\\s+2\\s+3\\.61\\s+0\\.0448")
  expect_manual_output_match(res, "\\(joint\\) \\(2 vs 1\\)\\s+1\\s+5\\.82\\s+0\\.0251")
  expect_manual_output_match(res, "\\(joint\\) \\(3 vs 1\\)\\s+1\\s+0\\.40\\s+0\\.5352")
  expect_manual_output_match(res, "Joint\\s+2\\s+3\\.61\\s+0\\.0448")
})

test_that("contrast: post option stores e() results (cholesterol.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "regress chol i.agegrp",
      "contrast r.agegrp, post",
      'display "E_CMD=" e(cmd)',
      'display "E_EST=" e(est_cmd)',
      'display "E_PROP=" e(properties)',
      'display "E_DFR=" e(df_r)',
      'display "E_KT=" e(k_terms)',
      'display "E_MM=" e(margin_method)',
      'display "E_BC=" colsof(e(b))',
      'display "E_VR=" rowsof(e(V))',
      'display "E_LR=" rowsof(e(L))',
      'display "E_FR=" colsof(e(F))',
      'display "E_PR=" colsof(e(p))'
    ),
    data = c("cholesterol")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "contrast")
  expect_identical(manual_tag(res, "E_EST"), "regress")
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_equal(manual_num(res, "E_DFR"), 70)
  expect_equal(manual_num(res, "E_KT"), 1)
  expect_identical(manual_tag(res, "E_MM"), "asbalanced")
  expect_equal(manual_num(res, "E_BC"), 4)
  expect_equal(manual_num(res, "E_VR"), 4)
  expect_equal(manual_num(res, "E_LR"), 4)
  expect_equal(manual_num(res, "E_FR"), 5)
  expect_equal(manual_num(res, "E_PR"), 5)
})

test_that("contrast: R oracle reproduces manual one-way and two-way tests", {
  d <- haven::read_dta(manual_data_path("cholesterol"))
  y <- as.numeric(d$chol)
  g <- factor(as.numeric(d$agegrp))
  fit <- lm(y ~ g)
  a <- anova(fit)
  mse <- a$`Sum Sq`[2] / a$Df[2]
  expect_equal(a$`F value`[1], 35.02, tolerance = 5e-3)
  expect_equal(a$Df[2], 70)
  expect_equal(mse, 106.688853, tolerance = 5e-4)

  means <- as.numeric(tapply(y, g, mean))
  se <- sqrt(2 * mse / 15)
  expect_equal(means, c(180.5198, 188.7233, 202.0608, 210.6704, 219.282),
               tolerance = 5e-4)
  ref_diffs <- means[-1] - means[1]
  expect_equal(unname(ref_diffs), c(8.203575, 21.54105, 30.15067, 38.76221),
               tolerance = 5e-4)
  expect_equal(unname((ref_diffs / se)^2), c(4.730951, 32.62, 63.91, 105.62),
               tolerance = 5e-2)
  adj_diffs <- diff(means)
  expect_equal(unname(adj_diffs), c(8.203575, 13.33748, 8.60962, 8.611533),
               tolerance = 5e-4)
  expect_equal(unname((adj_diffs / se)^2), c(4.730951, 12.50517, 5.21087, 5.213185),
               tolerance = 5e-3)

  P <- contr.poly(5)[as.numeric(g), , drop = FALSE]
  pf <- lm(y ~ P[, 1] + P[, 2] + P[, 3] + P[, 4])
  pa <- anova(pf)
  expect_equal(unname(pa$`F value`[1:4]), c(139.11, 0.15, 0.37, 0.43), tolerance = 1e-2)
  ss_joint <- sum(pa$`Sum Sq`[2:4])
  f_joint <- (ss_joint / 3) / (pa$`Sum Sq`[5] / pa$Df[5])
  expect_equal(f_joint, 0.32, tolerance = 5e-3)
  expect_equal(pf(f_joint, 3, pa$Df[5], lower.tail = FALSE), 0.8129, tolerance = 5e-4)

  b <- haven::read_dta(manual_data_path("bpchange"))
  bfit <- lm(as.numeric(bpchange) ~ factor(dose) * factor(gender), data = b)
  ba <- anova(bfit)
  mse_b <- ba$`Sum Sq`[4] / ba$Df[4]
  expect_equal(ba$`F value`[1:3], c(223.64, 164.85, 21.66), tolerance = 5e-2)
  expect_equal(mse_b, 2.1541355, tolerance = 5e-5)

  cells <- tapply(as.numeric(b$bpchange), list(b$dose, b$gender), mean)
  expect_equal(unname(cells[, 1]), c(-7.35384, -13.73386, -16.82108), tolerance = 5e-4)
  expect_equal(unname(cells[, 2]), c(3.706567, -6.584167, -14.387951), tolerance = 5e-4)
})
