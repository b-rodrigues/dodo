# Stata 19 Base Reference Manual — glm
# https://www.stata.com/manuals/rglm.pdf
#
# Example 1 (lbw.dta):
#   use "lbw.dta", clear
#   glm low age lwt i.race smoke ptl ht ui, family(binomial) link(logit)
#   glm, eform
#   estat ic
#
# Example 2 (ldose.dta):
#   use "ldose.dta", clear
#   list, sep(4)
#   glm r ldose, family(binomial n) link(logit)
#   glm r ldose, family(binomial n) link(cloglog)
#   glm r ldose, f(b n) l(l)
#   glm r ldose, f(b n) l(cl)
#
# Technical note — factor variables (beetle.dta):
#   use "beetle.dta", clear
#   list, sep(0)
#   glm r i.beetle ldose, family(bin n) link(cloglog)
#   glm r beetle##c.ldose, family(bin n) link(cloglog)
#
# Example 3 — variance estimators (beetle.dta):
#   glm r beetle##c.ldose, f(bin n) l(cloglog) ltol(1e-13) irls
#   glm r beetle##c.ldose, f(b n) l(cl) ltol(1e-15) irls vce(oim) noheader nolog
#   glm r beetle##c.ldose, f(b n) l(cl) vce(robust) noheader nolog
#   glm r beetle##c.ldose, f(b n) l(cl) irls ltol(1e-15) vce(robust) noheader nolog
#   glm r beetle##c.ldose, f(b n) l(cl) vce(opg) noheader nolog
#
# Example 4 — HAC and bootstrap variance estimators (idle2.dta):
#   use "idle2.dta", clear
#   list usr idle time
#   display 30/28
#   tsset time
#   glm usr idle, vce(hac nwest 3) vfactor(1.0714286)
#   glm usr idle, fam(gamma) link(log) vce(hac gallant 3)
#   set seed 1
#   glm usr idle, fam(gamma) link(log) vce(bootstrap, reps(100) nodots)
#
# Example 5 — user-defined variance and link functions (airline.dta):
#   program mylog ... end
#   program mypois ... end
#   use "airline.dta", clear
#   list airline injuries n XYZowned
#   generate lnN=ln(n)
#   glm injuries XYZowned lnN, f(mypois) l(mylog) scale(1)
#
# Example 6 — user-defined link with binomial denominator (beetle.dta):
#   program mylog2 ... end
#   use "beetle.dta", clear
#   glm r ldose, f(bin n) l(mylog2) irls

test_that("glm: manual example 1 Bernoulli logit, eform replay, stored results, and estat ic", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "glm low age lwt i.race smoke ptl ht ui, family(binomial) link(logit)",
      'display "E_N=" e(N)',
      'display "E_K=" e(k)',
      'display "E_DFM=" e(df_m)',
      'display "E_DF=" e(df)',
      'display "E_PHI=" e(phi)',
      'display "E_AIC=" e(aic)',
      'display "E_BIC=" e(bic)',
      'display "E_LL=" e(ll)',
      'display "E_DEV=" e(deviance)',
      'display "E_DEV_P=" e(deviance_p)',
      'display "E_DISPERS=" e(dispers)',
      'display "E_DISPERS_P=" e(dispers_p)',
      'display "E_RANK=" e(rank)',
      'display "E_CONV=" e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_OPT=" e(opt)',
      'display "E_VCE=" e(vce)',
      'display "E_VCETYPE=" e(vcetype)',
      'display "B_AGE=" _b[age]',
      'display "B_CONS=" _b[_cons]',
      'display "SE_AGE=" _se[age]',
      'display "RT_AGE=" r(table)[1,1]',
      'display "RT_SE_AGE=" r(table)[2,1]',
      "glm, eform",
      'display "EF_RT_AGE=" r(table)[1,1]',
      'display "EF_RT_SE_AGE=" r(table)[2,1]',
      'display "EF_RT_CONS=" r(table)[1,9]',
      "estat ic"
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Generalized linear models\\s+Number of obs\\s+=\\s+189")
  expect_manual_output_match(res, "Optimization\\s*:\\s*ML\\s+Residual df\\s+=\\s+180")
  expect_manual_output_match(res, "Scale parameter\\s*=\\s+1")
  expect_manual_output_match(res, "Deviance\\s+=\\s+201\\.4479911\\s+\\(1/df\\) Deviance =\\s+1\\.119156")
  # Exact MLE (R glm epsilon=1e-15, max|grad|=2.8e-12) gives Pearson = 182.0233426208.
  expect_manual_output_match(res, "Pearson\\s+=\\s+182\\.023342[56]\\s+\\(1/df\\) Pearson =\\s+1\\.011241")
  expect_manual_output_match(res, "Variance function: V\\(u\\) = u\\*\\(1-u\\)\\s+\\[Bernoulli\\]")
  expect_manual_output_match(res, "Link function\\s+: g\\(u\\) = ln\\(u/\\(1-u\\)\\)\\s+\\[Logit\\]")
  expect_manual_output_match(res, "AIC\\s+=\\s+1\\.1611")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-100\\.7239956\\s+BIC\\s+=\\s+-742\\.0665")

  expect_manual_output_match(res, "age\\s+-\\s*\\.0271003\\s+\\.0364504\\s+-0\\.74\\s+0\\.457\\s+-\\s*\\.0985418\\s+\\.0443412")
  expect_manual_output_match(res, "lwt\\s+-\\s*\\.0151508\\s+\\.0069259\\s+-2\\.19\\s+0\\.029\\s+-\\s*\\.0287253\\s+-\\s*\\.0015763")
  expect_manual_output_match(res, "Black\\s+1\\.262647\\s+\\.5264101\\s+2\\.40\\s+0\\.016\\s+\\.2309024\\s+2\\.294392")
  expect_manual_output_match(res, "Other\\s+\\.8620792\\s+\\.4391532\\s+1\\.96\\s+0\\.050\\s+\\.0013548\\s+1\\.722804")
  expect_manual_output_match(res, "smoke\\s+\\.9233448\\s+\\.4008266\\s+2\\.30\\s+0\\.021\\s+\\.137739\\s+1\\.708951")
  expect_manual_output_match(res, "ptl\\s+\\.5418366\\s+\\.346249\\s+1\\.56\\s+0\\.118\\s+-\\s*\\.136799\\s+1\\.220472")
  expect_manual_output_match(res, "ht\\s+1\\.832518\\s+\\.6916292\\s+2\\.65\\s+0\\.008\\s+\\.4769494\\s+3\\.188086")
  expect_manual_output_match(res, "ui\\s+\\.7585135\\s+\\.4593768\\s+1\\.65\\s+0\\.099\\s+-\\s*\\.1418484\\s+1\\.658875")
  expect_manual_output_match(res, "_cons\\s+\\.4612239\\s+1\\.20459\\s+0\\.38\\s+0\\.702\\s+-1\\.899729\\s+2\\.822176")

  expect_manual_output_match(res, "low\\s+Odds ratio\\s+[Ss]td\\. err\\.")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0354759\\s+-0\\.74\\s+0\\.457\\s+\\.9061578\\s+1\\.045339")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0068217\\s+-2\\.19\\s+0\\.029\\s+\\.9716834\\s+\\.9984249")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+1\\.860737\\s+2\\.40\\s+0\\.016\\s+1\\.259736\\s+9\\.918406")
  expect_manual_output_match(res, "Other\\s+2\\.368079\\s+1\\.039949\\s+1\\.96\\s+0\\.050\\s+1\\.001356\\s+5\\.600207")
  expect_manual_output_match(res, "smoke\\s+2\\.517698\\s+1\\.00916\\s+2\\.30\\s+0\\.021\\s+1\\.147676\\s+5\\.523162")
  expect_manual_output_match(res, "ptl\\s+1\\.719161\\s+\\.5952579\\s+1\\.56\\s+0\\.118\\s+\\.8721455\\s+3\\.388787")
  expect_manual_output_match(res, "ht\\s+6\\.249602\\s+4\\.322408\\s+2\\.65\\s+0\\.008\\s+1\\.611152\\s+24\\.24199")
  expect_manual_output_match(res, "ui\\s+2\\.1351\\s+\\.9808153\\s+1\\.65\\s+0\\.099\\s+\\.8677528\\s+5\\.2534")
  expect_manual_output_match(res, "_cons\\s+1\\.586014\\s+1\\.910496\\s+0\\.38\\s+0\\.702\\s+\\.1496092\\s+16\\.8134")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")

  expect_manual_output_match(res, "\\.\\s+189\\s+\\.\\s+-100\\.724\\s+9\\s+219\\.448\\s+248\\.6237")

  # Stored e() scalars & macros documented in Stata 19 Stored results.
  expect_equal(manual_num(res, "E_N"), 189)
  expect_equal(manual_num(res, "E_K"), 9)
  expect_equal(manual_num(res, "E_DFM"), 8)
  expect_equal(manual_num(res, "E_DF"), 180)
  expect_equal(manual_num(res, "E_PHI"), 1)
  expect_equal(manual_num(res, "E_AIC"), 1.1611, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_BIC"), -742.0665, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_LL"), -100.7239956, tolerance = 5e-8)
  expect_equal(manual_num(res, "E_DEV"), 201.4479911, tolerance = 5e-8)
  expect_equal(manual_num(res, "E_DEV_P"), 182.0233426, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_DISPERS"), 1.119156, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_DISPERS_P"), 1.011241, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_RANK"), 9)
  expect_equal(manual_num(res, "E_CONV"), 1)
  expect_identical(manual_tag(res, "E_CMD"), "glm")
  expect_identical(manual_tag(res, "E_DEPVAR"), "low")
  expect_identical(manual_tag(res, "E_OPT"), "ml")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_identical(manual_tag(res, "E_VCETYPE"), "OIM")
  expect_equal(manual_num(res, "B_AGE"), -0.0271003, tolerance = 5e-8)
  expect_equal(manual_num(res, "B_CONS"), 0.4612239, tolerance = 5e-8)
  expect_equal(manual_num(res, "SE_AGE"), 0.0364504, tolerance = 5e-8)
  expect_equal(manual_num(res, "RT_AGE"), -0.0271003, tolerance = 5e-8)
  expect_equal(manual_num(res, "RT_SE_AGE"), 0.0364504, tolerance = 5e-8)
  # Replay with eform must update r(table) to exponentiated estimates.
  expect_equal(manual_num(res, "EF_RT_AGE"), 0.9732636, tolerance = 5e-8)
  expect_equal(manual_num(res, "EF_RT_SE_AGE"), 0.0354759, tolerance = 5e-8)
  expect_equal(manual_num(res, "EF_RT_CONS"), 1.586014, tolerance = 5e-7)
})

test_that("glm: manual example 2 grouped binomial logit, cloglog, and abbreviations", {
  res <- run_manual_example(
    c(
      'use "ldose.dta", clear',
      "list, sep(4)",
      "glm r ldose, family(binomial n) link(logit)",
      'display "L_N=" e(N)',
      'display "L_DEV=" e(deviance)',
      'display "L_DEV_P=" e(deviance_p)',
      'display "L_LL=" e(ll)',
      'display "L_AIC=" e(aic)',
      'display "L_BIC=" e(bic)',
      'display "L_M=" e(m)',
      "glm r ldose, family(binomial n) link(cloglog)",
      'display "C_DEV=" e(deviance)',
      'display "C_DEV_P=" e(deviance_p)',
      'display "C_LL=" e(ll)',
      'display "C_AIC=" e(aic)',
      'display "C_BIC=" e(bic)',
      "glm r ldose, f(b n) l(l)",
      'display "ABBR_L_LL=" e(ll)',
      "glm r ldose, f(b n) l(cl)",
      'display "ABBR_C_LL=" e(ll)'
    ),
    data = "ldose"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+1\\.6907\\s+59\\s+6")
  expect_manual_output_match(res, "2\\.\\s+1\\.7242\\s+60\\s+13")
  expect_manual_output_match(res, "3\\.\\s+1\\.7552\\s+62\\s+18")
  expect_manual_output_match(res, "4\\.\\s+1\\.7842\\s+56\\s+28")
  expect_manual_output_match(res, "5\\.\\s+1\\.8113\\s+63\\s+52")
  expect_manual_output_match(res, "6\\.\\s+1\\.8369\\s+59\\s+53")
  expect_manual_output_match(res, "7\\.\\s+1\\.861\\s+62\\s+61")
  expect_manual_output_match(res, "8\\.\\s+1\\.8839\\s+60\\s+60")

  expect_manual_output_match(res, "Generalized linear models\\s+Number of obs\\s+=\\s+8")
  expect_manual_output_match(res, "Residual df\\s+=\\s+6")
  expect_manual_output_match(res, "Deviance\\s+=\\s+11\\.23220702\\s+\\(1/df\\) Deviance =\\s+1\\.872035")
  expect_manual_output_match(res, "Pearson\\s+=\\s+10\\.0267936\\s+\\(1/df\\) Pearson =\\s+1\\.671132")
  expect_manual_output_match(res, "Variance function: V\\(u\\) = u\\*\\(1-u/n\\)\\s+\\[Binomial\\]")
  expect_manual_output_match(res, "Link function\\s+: g\\(u\\) = ln\\(u/\\(n-u\\)\\)\\s+\\[Logit\\]")
  expect_manual_output_match(res, "AIC\\s+=\\s+5\\.178781")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-18\\.71512262\\s+BIC\\s+=\\s+-1\\.244442")
  expect_manual_output_match(res, "ldose\\s+34\\.27034\\s+2\\.912141\\s+11\\.77\\s+0\\.000\\s+28\\.56265\\s+39\\.97803")
  expect_manual_output_match(res, "_cons\\s+-60\\.71747\\s+5\\.180713\\s+-11\\.72\\s+0\\.000\\s+-70\\.87149\\s+-50\\.56346")

  expect_manual_output_match(res, "Deviance\\s+=\\s+3\\.446418004\\s+\\(1/df\\) Deviance =\\s+\\.574403")
  expect_manual_output_match(res, "Pearson\\s+=\\s+3\\.294675153\\s+\\(1/df\\) Pearson =\\s+\\.5491125")
  expect_manual_output_match(res, "AIC\\s+=\\s+4\\.205557")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-14\\.82222811\\s+BIC\\s+=\\s+-9\\.030231")
  expect_manual_output_match(res, "Link function\\s+: g\\(u\\) = ln\\(-ln\\(1-u/n\\)\\)\\s+\\[Complementary log- ?log\\]")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+1\\.793089\\s+12\\.29\\s+0\\.000\\s+18\\.52679\\s+25\\.55557")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+3\\.229047\\s+-12\\.26\\s+0\\.000\\s+-45\\.90114\\s+-33\\.24351")

  expect_equal(manual_num(res, "L_N"), 8)
  expect_equal(manual_num(res, "L_DEV"), 11.23220702, tolerance = 5e-9)
  expect_equal(manual_num(res, "L_DEV_P"), 10.0267936, tolerance = 5e-8)
  expect_equal(manual_num(res, "L_LL"), -18.71512262, tolerance = 5e-9)
  expect_equal(manual_num(res, "L_AIC"), 5.178781, tolerance = 5e-7)
  expect_equal(manual_num(res, "L_BIC"), -1.244442, tolerance = 5e-7)
  expect_identical(manual_tag(res, "L_M"), "n")
  expect_equal(manual_num(res, "C_DEV"), 3.446418004, tolerance = 5e-10)
  expect_equal(manual_num(res, "C_DEV_P"), 3.294675153, tolerance = 5e-10)
  expect_equal(manual_num(res, "C_LL"), -14.82222811, tolerance = 5e-9)
  expect_equal(manual_num(res, "C_AIC"), 4.205557, tolerance = 5e-7)
  expect_equal(manual_num(res, "C_BIC"), -9.030231, tolerance = 5e-7)
  expect_equal(manual_num(res, "ABBR_L_LL"), -18.71512262, tolerance = 5e-9)
  expect_equal(manual_num(res, "ABBR_C_LL"), -14.82222811, tolerance = 5e-9)
})

test_that("glm: manual technical note factor variables on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "list, sep(0)",
      "glm r i.beetle ldose, family(bin n) link(cloglog)",
      'display "B1_DEV=" e(deviance)',
      'display "B1_LL=" e(ll)',
      "glm r beetle##c.ldose, family(bin n) link(cloglog)",
      'display "B2_DEV=" e(deviance)',
      'display "B2_LL=" e(ll)'
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+Destructive flour\\s+1\\.6907\\s+59\\s+6")
  expect_manual_output_match(res, "5\\.\\s+Destructive flour\\s+1\\.8113\\s+63\\s+52")
  expect_manual_output_match(res, "23\\.\\s+Mealworm\\s+1\\.861\\s+64\\s+23")
  expect_manual_output_match(res, "24\\.\\s+Mealworm\\s+1\\.8839\\s+58\\s+22")

  # Shift-factor model: r i.beetle ldose.
  expect_manual_output_match(res, "Generalized linear models\\s+Number of obs\\s+=\\s+24")
  expect_manual_output_match(res, "Residual df\\s+=\\s+20")
  expect_manual_output_match(res, "Deviance\\s+=\\s+73\\.76505595\\s+\\(1/df\\) Deviance =\\s+3\\.688253")
  expect_manual_output_match(res, "Pearson\\s+=\\s+71\\.8901173[01]?\\s+\\(1/df\\) Pearson =\\s+3\\.594506")
  expect_manual_output_match(res, "AIC\\s+=\\s+6\\.74547")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-76\\.94564525\\s+BIC\\s+=\\s+10\\.20398")
  expect_manual_output_match(res, "Red flour\\s+-\\.0910396\\s+\\.1076132\\s+-0\\.85\\s+0\\.398\\s+-\\.3019576\\s+\\.1198783")
  expect_manual_output_match(res, "Mealworm\\s+-1\\.836058\\s+\\.1307125\\s+-14\\.05\\s+0\\.000\\s+-2\\.09225\\s+-1\\.579867")
  expect_manual_output_match(res, "ldose\\s+19\\.41558\\s+\\.9954265\\s+19\\.50\\s+0\\.000\\s+17\\.46458\\s+21\\.36658")
  expect_manual_output_match(res, "_cons\\s+-34\\.84602\\s+1\\.79333\\s+-19\\.43\\s+0\\.000\\s+-38\\.36089\\s+-31\\.33116")

  # Interaction model: r beetle##c.ldose.
  expect_manual_output_match(res, "Residual df\\s+=\\s+18")
  expect_manual_output_match(res, "Deviance\\s+=\\s+50\\.16972096\\s+\\(1/df\\) Deviance =\\s+2\\.787207")
  expect_manual_output_match(res, "Pearson\\s+=\\s+49\\.28422567\\s+\\(1/df\\) Pearson =\\s+2\\.738013")
  expect_manual_output_match(res, "AIC\\s+=\\s+5\\.928998")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-65\\.14797776\\s+BIC\\s+=\\s+-7\\.035248")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+4\\.470882\\s+-0\\.18\\s+0\\.858\\s+-9\\.562098\\s+7\\.963438")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+4\\.586429\\s+3\\.88\\s+0\\.000\\s+8\\.798172\\s+26\\.77664")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+1\\.793089\\s+12\\.29\\s+0\\.000\\s+18\\.52679\\s+25\\.55557")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+2\\.478477\\s+0\\.15\\s+0\\.877\\s+-4\\.473855\\s+5\\.241596")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+2\\.526412\\s+-4\\.25\\s+0\\.000\\s+-15\\.67768\\s+-5\\.774321")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+3\\.229047\\s+-12\\.26\\s+0\\.000\\s+-45\\.90114\\s+-33\\.24351")

  expect_equal(manual_num(res, "B1_DEV"), 73.76505595, tolerance = 5e-9)
  expect_equal(manual_num(res, "B1_LL"), -76.94564525, tolerance = 5e-9)
  expect_equal(manual_num(res, "B2_DEV"), 50.16972096, tolerance = 5e-9)
  expect_equal(manual_num(res, "B2_LL"), -65.14797776, tolerance = 5e-9)
})

test_that("glm: manual example 3 IRLS EIM on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(bin n) l(cloglog) ltol(1e-13) irls",
      'display "E_OPT=" e(opt)',
      'display "E_DEV=" e(deviance)',
      'display "E_DEV_P=" e(deviance_p)',
      'display "E_BIC=" e(bic)'
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Optimization\\s*:\\s*MQL Fisher scoring")
  expect_manual_output_match(res, "\\(IRLS EIM\\)")
  expect_manual_output_match(res, "Deviance\\s+=\\s+50\\.16972096")
  expect_manual_output_match(res, "Pearson\\s+=\\s+49\\.28422528")
  expect_manual_output_match(res, "\\bEIM\\b")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+4\\.586649\\s+-0\\.17\\s+0\\.862\\s+-9\\.788997\\s+8\\.190337")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+4\\.624834\\s+3\\.85\\s+0\\.000\\s+8\\.7229\\s+26\\.85192")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+1\\.799356\\s+12\\.25\\s+0\\.000\\s+18\\.5145\\s+25\\.56785")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+2\\.544068\\s+0\\.15\\s+0\\.880\\s+-4\\.602411\\s+5\\.370152")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+2\\.548176\\s+-4\\.21\\s+0\\.000\\s+-15\\.72033\\s+-5\\.731665")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+3\\.240274\\s+-12\\.21\\s+0\\.000\\s+-45\\.92314\\s+-33\\.2215")
  expect_identical(manual_tag(res, "E_OPT"), "irls")
  expect_equal(manual_num(res, "E_DEV"), 50.16972096, tolerance = 5e-9)
  expect_equal(manual_num(res, "E_DEV_P"), 49.28422528, tolerance = 5e-8)
  expect_equal(manual_num(res, "E_BIC"), -7.035248, tolerance = 5e-7)
})

test_that("glm: manual example 3 IRLS vce(oim) noheader nolog on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(b n) l(cl) ltol(1e-15) irls vce(oim) noheader nolog"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_false(any(grepl("Generalized linear models", res$lines)))
  expect_manual_output_match(res, "\\bOIM\\b")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+4\\.470882\\s+-0\\.18\\s+0\\.858\\s+-9\\.562098\\s+7\\.963438")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+4\\.586429\\s+3\\.88\\s+0\\.000\\s+8\\.798172\\s+26\\.77664")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+1\\.793089\\s+12\\.29\\s+0\\.000\\s+18\\.52679\\s+25\\.55557")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+2\\.478477\\s+0\\.15\\s+0\\.877\\s+-4\\.473855\\s+5\\.241596")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+2\\.526412\\s+-4\\.25\\s+0\\.000\\s+-15\\.67768\\s+-5\\.774321")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+3\\.229047\\s+-12\\.26\\s+0\\.000\\s+-45\\.90114\\s+-33\\.24351")
})

test_that("glm: manual example 3 vce(robust) on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(b n) l(cl) vce(robust)",
      'display "E_VCE=" e(vce)',
      'display "E_VCETYPE=" e(vcetype)'
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s+Robust\\s*$")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+5\\.733049\\s+-0\\.14\\s+0\\.889\\s+-12\\.0359\\s+10\\.43724")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+5\\.158477\\s+3\\.45\\s+0\\.001\\s+7\\.676977\\s+27\\.89784")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+\\.8998551\\s+24\\.49\\s+0\\.000\\s+20\\.27749\\s+23\\.80486")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+3\\.174427\\s+0\\.12\\s+0\\.904\\s+-5\\.837892\\s+6\\.605633")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+2\\.800606\\s+-3\\.83\\s+0\\.000\\s+-16\\.21508\\s+-5\\.236912")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+1\\.621306\\s+-24\\.41\\s+0\\.000\\s+-42\\.75003\\s+-36\\.39462")
  expect_identical(manual_tag(res, "E_VCE"), "robust")
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
})

test_that("glm: manual example 3 vce(robust) noheader nolog on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(b n) l(cl) vce(robust) noheader nolog"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_false(any(grepl("Generalized linear models", res$lines)))
  expect_manual_output_match(res, "^\\s+Robust\\s*$")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+\\.8998551\\s+24\\.49\\s+0\\.000\\s+20\\.27749\\s+23\\.80486")
})

test_that("glm: manual example 3 IRLS vce(robust) Semirobust on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(b n) l(cl) irls ltol(1e-15) vce(robust) noheader nolog"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bSemirobust\\b")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+6\\.288963\\s+-0\\.13\\s+0\\.899\\s+-13\\.12547\\s+11\\.52681")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+5\\.255307\\s+3\\.38\\s+0\\.001\\s+7\\.487194\\s+28\\.08762")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+\\.9061566\\s+24\\.32\\s+0\\.000\\s+20\\.26514\\s+23\\.81721")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+3\\.489723\\s+0\\.11\\s+0\\.912\\s+-6\\.455861\\s+7\\.223603")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+2\\.855897\\s+-3\\.76\\s+0\\.000\\s+-16\\.32345\\s+-5\\.128542")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+1\\.632544\\s+-24\\.24\\s+0\\.000\\s+-42\\.77205\\s+-36\\.3726")
})

test_that("glm: manual example 3 vce(opg) on beetle data", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, f(b n) l(cl) vce(opg) noheader nolog"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bOPG\\b")
  expect_manual_output_match(res, "Red flour\\s+-\\.79933\\s+6\\.664045\\s+-0\\.12\\s+0\\.905\\s+-13\\.86062\\s+12\\.26196")
  expect_manual_output_match(res, "Mealworm\\s+17\\.78741\\s+6\\.838505\\s+2\\.60\\s+0\\.009\\s+4\\.384183\\s+31\\.19063")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+3\\.572983\\s+6\\.17\\s+0\\.000\\s+15\\.03826\\s+29\\.0441")
  expect_manual_output_match(res, "Red flour#c\\.ldose\\s+\\.3838708\\s+3\\.700192\\s+0\\.10\\s+0\\.917\\s+-6\\.868372\\s+7\\.636114")
  expect_manual_output_match(res, "Mealworm#c\\.ldose\\s+-10\\.726\\s+3\\.796448\\s+-2\\.83\\s+0\\.005\\s+-18\\.1669\\s+-3\\.285097")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+6\\.433101\\s+-6\\.15\\s+0\\.000\\s+-52\\.18097\\s+-26\\.96368")
})

test_that("glm: manual example 4 HAC Newey-West on idle2 data", {
  res <- run_manual_example(
    c(
      'use "idle2.dta", clear',
      "list usr idle time",
      "display 30/28",
      "tsset time",
      "glm usr idle, vce(hac nwest 3) vfactor(1.0714286)"
    ),
    data = "idle2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+0\\s+100\\s+1")
  expect_manual_output_match(res, "30\\.\\s+1\\s+98\\s+30")
  expect_manual_output_match(res, "1\\.0714286")
  expect_manual_output_match(res, "Time variable: time, 1 to 30")
  expect_manual_output_match(res, "HAC kernel \\(lags\\): Newey- ?West \\(3\\)")
  expect_manual_output_match(res, "Deviance\\s+=\\s+209\\.8123165\\s+\\(1/df\\) Deviance =\\s+7\\.493297")
  expect_manual_output_match(res, "AIC\\s+=\\s+4\\.916226")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-71\\.74339627\\s+BIC\\s+=\\s+114\\.5788")
  expect_manual_output_match(res, "idle\\s+-\\.2281501\\s+\\.0690928\\s+-3\\.30\\s+0\\.001\\s+-\\.3635694\\s+-\\.0927307")
  expect_manual_output_match(res, "_cons\\s+23\\.13483\\s+6\\.327033\\s+3\\.66\\s+0\\.000\\s+10\\.73407\\s+35\\.53558")
})

test_that("glm: manual example 4 HAC Gallant gamma log on idle2 data", {
  res <- run_manual_example(
    c(
      'use "idle2.dta", clear',
      "tsset time",
      "glm usr idle, fam(gamma) link(log) vce(hac gallant 3)"
    ),
    data = "idle2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variance function: V\\(u\\) = u\\^2\\s+\\[Gamma\\]")
  expect_manual_output_match(res, "Link function\\s+: g\\(u\\) = ln\\(u\\)\\s+\\[Log\\]")
  expect_manual_output_match(res, "HAC kernel \\(lags\\): Gallant \\(3\\)")
  expect_manual_output_match(res, "Deviance\\s+=\\s+9\\.908506707\\s+\\(1/df\\) Deviance =\\s+\\.3538752")
  expect_manual_output_match(res, "Pearson\\s+=\\s+12\\.07628677\\s+\\(1/df\\) Pearson =\\s+\\.431296")
  expect_manual_output_match(res, "AIC\\s+=\\s+4\\.196731")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-60\\.95096484\\s+BIC\\s+=\\s+-85\\.32502")
  expect_manual_output_match(res, "idle\\s+-\\.0796609\\s+\\.0184647\\s+-4\\.31\\s+0\\.000\\s+-\\.115851\\s+-\\.0434708")
  expect_manual_output_match(res, "_cons\\s+7\\.771011\\s+1\\.510198\\s+5\\.15\\s+0\\.000\\s+4\\.811078\\s+10\\.73094")
})

test_that("glm: manual example 4 vce(bootstrap) gamma log on idle2 data", {
  res <- run_manual_example(
    c(
      'use "idle2.dta", clear',
      "set seed 1",
      "glm usr idle, fam(gamma) link(log) vce(bootstrap, reps(100) nodots)"
    ),
    data = "idle2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bootstrap")
  expect_manual_output_match(res, "Deviance\\s+=\\s+9\\.908506707\\s+\\(1/df\\) Deviance =\\s+\\.3538752")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-60\\.95096484\\s+BIC\\s+=\\s+-85\\.32502")
  expect_manual_output_match(res, "idle\\s+-\\.0796609\\s+\\.016657\\s+-4\\.78\\s+0\\.000\\s+-\\.1123081\\s+-\\.0470137")
  expect_manual_output_match(res, "_cons\\s+7\\.771011\\s+1\\.378037\\s+5\\.64\\s+0\\.000\\s+5\\.070108\\s+10\\.47192")
})

test_that("glm: manual example 5 user-defined mypois and mylog on airline data", {
  res <- run_manual_example(
    c(
      "program mylog",
      "    version 19",
      "    args todo eta mu return",
      "    if `todo' == -1 {",
      '        global SGLM_lt "My Log"',
      '        global SGLM_lf "ln(u)"',
      "        exit",
      "    }",
      "    if `todo' == 0 {",
      "        gen double `eta' = ln(`mu')",
      "        exit",
      "    }",
      "    if `todo' == 1 {",
      "        gen double `mu' = exp(`eta')",
      "        exit",
      "    }",
      "    if `todo' == 2 {",
      "        gen double `return' = `mu'",
      "        exit",
      "    }",
      "    if `todo' == 3 {",
      "        gen double `return' = `mu'",
      "        exit",
      "    }",
      '    di as error "Unknown call to glm link function"',
      "    exit 198",
      "end",
      "program mypois",
      "    version 19",
      "    args todo eta mu return",
      "    if `todo' == -1 {",
      '        local y "$SGLM_y"',
      '        local touse "`eta\'"',
      "        capture assert `y'>=0 if `touse'",
      "        if _rc {",
      '            di as error `"dependent variable `y\' has negative values"\'',
      "            exit 499",
      "        }",
      '        global SGLM_vt "My Poisson"',
      '        global SGLM_vf "u"',
      '        global SGLM_mu "glim_mu 0 ."',
      "        exit",
      "    }",
      "    if `todo' == 0 {",
      "        gen double `eta' = ln(`mu')",
      "        exit",
      "    }",
      "    if `todo' == 1 {",
      "        gen double `return' = `mu'",
      "        exit",
      "    }",
      "    if `todo' == 2 {",
      "        gen byte `return' = 1",
      "        exit",
      "    }",
      "    if `todo' == 3 {",
      '        local y "$SGLM_y"',
      '        if "`y\'" == "" {',
      '            local y "`e(depvar)\'"',
      "        }",
      "        gen double `return' = cond(`y'==0, 2*`mu', 2*(`y'*ln(`y'/`mu')-(`y'-`mu')))",
      "        exit",
      "    }",
      "    if `todo' == 4 {",
      '        local y "$SGLM_y"',
      '        if "`y\'" == "" {',
      '            local y "`e(depvar)\'"',
      "        }",
      "        gen double `return' = 1.5*(`y'^(2/3)-`mu'^(2/3)) / `mu'^(1/6)",
      "        exit",
      "    }",
      "    if `todo' == 5 {",
      '        local y "$SGLM_y"',
      '        if "`y\'" == "" {',
      '            local y "`e(depvar)\'"',
      "        }",
      "        gen double `return' = -`mu'+`y'*ln(`mu')-lngamma(`y'+1)",
      "        exit",
      "    }",
      "    if `todo' == 6 {",
      "        gen double `return' = 1/(6*sqrt(`mu'))",
      "        exit",
      "    }",
      '    di as error "Unknown call to glm variance function"',
      "    error 198",
      "end",
      'use "airline.dta", clear',
      "list airline injuries n XYZowned",
      "generate lnN=ln(n)",
      "glm injuries XYZowned lnN, f(mypois) l(mylog) scale(1)"
    ),
    data = "airline"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+11\\s+0\\.0950\\s+1")
  expect_manual_output_match(res, "9\\.\\s+9\\s+3\\s+0\\.0629\\s+1")
  expect_manual_output_match(res, "Deviance\\s+=\\s+12\\.70432823\\s+\\(1/df\\) Deviance =\\s+2\\.117388")
  expect_manual_output_match(res, "Pearson\\s+=\\s+12\\.7695081\\s+\\(1/df\\) Pearson =\\s+2\\.128251")
  expect_manual_output_match(res, "\\[My Poisson\\]")
  expect_manual_output_match(res, "\\[My Log\\]")
  expect_manual_output_match(res, "AIC\\s+=\\s+5\\.629395")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-22\\.33227605\\s+BIC\\s+=\\s+-\\.4790192")
  expect_manual_output_match(res, "XYZowned\\s+\\.6840668\\s+\\.3895877\\s+1\\.76\\s+0\\.079\\s+-\\.0795111\\s+1\\.447645")
  expect_manual_output_match(res, "lnN\\s+1\\.424169\\s+\\.3725155\\s+3\\.82\\s+0\\.000\\s+\\.6940517\\s+2\\.154286")
  expect_manual_output_match(res, "_cons\\s+4\\.863891\\s+\\.7090501\\s+6\\.86\\s+0\\.000\\s+3\\.474178\\s+6\\.253603")
})

test_that("glm: manual example 6 user-defined mylog2 with binomial family on beetle data", {
  res <- run_manual_example(
    c(
      "program mylog2",
      "    version 19",
      "    args todo eta mu return",
      "    if `todo' == -1 {",
      '        global SGLM_lt "My Log, Version 2"',
      '        if "$SGLM_m" == "1" {',
      '            global SGLM_lf "ln(u)"',
      "        }",
      '        else global SGLM_lf "ln(u/$SGLM_m)"',
      "        exit",
      "    }",
      "    if `todo' == 0 {",
      "        gen double `eta' = ln(`mu'/$SGLM_m)",
      "        exit",
      "    }",
      "    if `todo' == 1 {",
      "        gen double `mu' = $SGLM_m*exp(`eta')",
      "        exit",
      "    }",
      "    if `todo' == 2 {",
      "        gen double `return' = `mu'",
      "        exit",
      "    }",
      "    if `todo' == 3 {",
      "        gen double `return' = `mu'",
      "        exit",
      "    }",
      '    di as error "Unknown call to glm link function"',
      "    exit 198",
      "end",
      'use "beetle.dta", clear',
      "glm r ldose, f(bin n) l(mylog2) irls"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Deviance\\s+=\\s+429\\.205599\\s+\\(1/df\\) Deviance =\\s+19\\.50935")
  expect_manual_output_match(res, "Pearson\\s+=\\s+413\\.088142\\s+\\(1/df\\) Pearson =\\s+18\\.77673")
  expect_manual_output_match(res, "\\[My Log, Version 2\\]")
  expect_manual_output_match(res, "BIC\\s+=\\s+359\\.2884")
  expect_manual_output_match(res, "ldose\\s+8\\.478908\\s+\\.4702808\\s+18\\.03\\s+0\\.000\\s+7\\.557175\\s+9\\.400642")
  expect_manual_output_match(res, "_cons\\s+-16\\.11006\\s+\\.8723167\\s+-18\\.47\\s+0\\.000\\s+-17\\.81977\\s+-14\\.40035")
})

test_that("glm: R oracle reproduces Bernoulli, grouped binomial, beetle, and idle2 models", {
  lbw <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  lbw$race <- factor(as.integer(lbw$race), levels = 1:3,
                     labels = c("White", "Black", "Other"))
  fit_lbw <- glm(low ~ age + lwt + race + smoke + ptl + ht + ui,
                 data = lbw, family = binomial())
  expect_equal(unname(coef(fit_lbw)),
               c(0.4612239, -0.0271003, -0.0151508, 1.262647,
                 0.8620792, 0.9233448, 0.5418366, 1.832518, 0.7585135),
               tolerance = 5e-5)
  expect_equal(as.numeric(logLik(fit_lbw)), -100.7239956, tolerance = 5e-5)
  expect_equal(fit_lbw$deviance, 201.4479911, tolerance = 5e-5)

  ldose <- as.data.frame(haven::read_dta(manual_data_path("ldose")))
  expect_equal(nrow(ldose), 8)
  fit_logit <- glm(cbind(r, n - r) ~ ldose, data = ldose,
                   family = binomial(link = "logit"))
  fit_cloglog <- glm(cbind(r, n - r) ~ ldose, data = ldose,
                     family = binomial(link = "cloglog"))
  expect_equal(unname(coef(fit_logit)),
               c(-60.71747, 34.27034), tolerance = 5e-5)
  expect_equal(fit_logit$deviance, 11.23220702, tolerance = 5e-5)
  expect_equal(unname(coef(fit_cloglog)),
               c(-39.57232, 22.04118), tolerance = 5e-5)
  expect_equal(fit_cloglog$deviance, 3.446418004, tolerance = 5e-5)

  beetle <- as.data.frame(haven::read_dta(manual_data_path("beetle")))
  beetle$beetle <- factor(as.integer(beetle$beetle), levels = 1:3,
                          labels = c("Destructive flour", "Red flour", "Mealworm"))
  fit_b1 <- glm(cbind(r, n - r) ~ beetle + ldose, data = beetle,
                family = binomial(link = "cloglog"))
  expect_equal(unname(coef(fit_b1)),
               c(-34.84602, -0.0910396, -1.836058, 19.41558), tolerance = 5e-5)
  expect_equal(fit_b1$deviance, 73.76505595, tolerance = 5e-5)
  fit_b2 <- glm(cbind(r, n - r) ~ beetle * ldose, data = beetle,
                family = binomial(link = "cloglog"))
  expect_equal(unname(coef(fit_b2)),
               c(-39.57232, -0.79933, 17.78741, 22.04118, 0.3838708, -10.726),
               tolerance = 5e-5)
  expect_equal(fit_b2$deviance, 50.16972096, tolerance = 5e-5)

  idle2 <- as.data.frame(haven::read_dta(manual_data_path("idle2")))
  fit_idle_lm <- glm(usr ~ idle, data = idle2, family = gaussian())
  expect_equal(unname(coef(fit_idle_lm)), c(23.13483, -0.2281501), tolerance = 5e-5)
  expect_equal(fit_idle_lm$deviance, 209.8123165, tolerance = 5e-5)
  # R's stats::Gamma rejects y == 0 (idle2 has four zeros); maximize Stata's
  # Gamma log-likelihood sum(-y/mu - log(mu)) directly.
  y_id <- idle2$usr
  x_id <- idle2$idle
  nll_gam <- function(b) {
    eta <- b[1] + b[2] * x_id
    sum(y_id / exp(eta) + eta)
  }
  opt_gam <- optim(c(7.5, -0.08), nll_gam, method = "Nelder-Mead",
                   control = list(reltol = 1e-15, maxit = 10000))
  mu_gam <- exp(opt_gam$par[1] + opt_gam$par[2] * x_id)
  dev_gam <- 2 * sum(ifelse(y_id == 0, 0, -log(y_id / mu_gam) + (y_id - mu_gam) / mu_gam))
  expect_equal(unname(opt_gam$par), c(7.771011, -0.0796609), tolerance = 5e-5)
  expect_equal(dev_gam, 9.908506707, tolerance = 5e-5)
  expect_equal(-opt_gam$value, -60.95096484, tolerance = 5e-5)
})
