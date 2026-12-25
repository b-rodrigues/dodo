# Stata 19 Base Reference Manual — glm
# https://www.stata.com/manuals/rglm.pdf
#
# Example 1 fits a Bernoulli logit model on lbw.dta, replays with eform, and
# displays estat ic:
#   glm low age lwt i.race smoke ptl ht ui, family(binomial) link(logit)
#   glm, eform
#   estat ic
#
# Example 2 fits grouped binomial logit and cloglog models on ldose.dta:
#   glm r ldose, family(binomial n) link(logit)
#   glm r ldose, family(binomial n) link(cloglog)

test_that("glm: manual example 1 Bernoulli logit, eform replay, and estat ic", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "glm low age lwt i.race smoke ptl ht ui, family(binomial) link(logit)",
      "glm, eform",
      "estat ic"
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Generalized linear models\\s+Number of obs\\s+=\\s+189")
  expect_manual_output_match(res, "Residual df\\s+=\\s+180")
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
})

test_that("glm: manual example 2 grouped binomial logit and cloglog models", {
  res <- run_manual_example(
    c(
      'use "ldose.dta", clear',
      "list, sep(4)",
      "glm r ldose, family(binomial n) link(logit)",
      "glm r ldose, family(binomial n) link(cloglog)"
    ),
    data = "ldose"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+1\\.6907\\s+59\\s+6")
  expect_manual_output_match(res, "8\\.\\s+1\\.8839\\s+60\\s+60")

  expect_manual_output_match(res, "Generalized linear models\\s+Number of obs\\s+=\\s+8")
  expect_manual_output_match(res, "Residual df\\s+=\\s+6")
  expect_manual_output_match(res, "Deviance\\s+=\\s+11\\.23220702\\s+\\(1/df\\) Deviance =\\s+1\\.872035")
  expect_manual_output_match(res, "AIC\\s+=\\s+5\\.178781")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-18\\.71512262\\s+BIC\\s+=\\s+-1\\.244442")
  expect_manual_output_match(res, "ldose\\s+34\\.27034\\s+2\\.912141\\s+11\\.77\\s+0\\.000\\s+28\\.56265\\s+39\\.97803")
  expect_manual_output_match(res, "_cons\\s+-60\\.71747\\s+5\\.180713\\s+-11\\.72\\s+0\\.000\\s+-70\\.87149\\s+-50\\.56346")

  expect_manual_output_match(res, "Deviance\\s+=\\s+3\\.446418004\\s+\\(1/df\\) Deviance =\\s+\\.574403")
  expect_manual_output_match(res, "AIC\\s+=\\s+4\\.205557")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-14\\.82222811\\s+BIC\\s+=\\s+-9\\.030231")
  expect_manual_output_match(res, "Link function\\s+: g\\(u\\) = ln\\(-ln\\(1-u/n\\)\\)\\s+\\[Complementary log- ?log\\]")
  expect_manual_output_match(res, "ldose\\s+22\\.04118\\s+1\\.793089\\s+12\\.29\\s+0\\.000\\s+18\\.52679\\s+25\\.55557")
  expect_manual_output_match(res, "_cons\\s+-39\\.57232\\s+3\\.229047\\s+-12\\.26\\s+0\\.000\\s+-45\\.90114\\s+-33\\.24351")
})

test_that("glm: R oracle reproduces Bernoulli and grouped binomial coefficients", {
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
})
