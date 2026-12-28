# Stata 19 Adaptive Designs Reference Manual — gsdesign usermethod
# https://www.stata.com/manuals/adaptgsdesignusermethod.pdf
#
# Quick-start myztest evaluator (default two-look and four-look designs with
# efficacy/futility), the superlogrank substantial-superiority evaluator and
# power sanity check, and a parser that customizes the printed title/parameters.

usermethod_myztest <- c(
  "program power_cmd_myztest, rclass",
  "    version 19",
  "    syntax, STDDiff(real) [ Alpha(real 0.05) Power(real 0.8) NFRACtional ]",
  "    tempname N",
  "    scalar `N' = ((invnormal(`power') + invnormal(1 - `alpha' / 2)) / `stddiff')^2",
  "    if (\"`nfractional'\" == \"\") {",
  "        scalar `N' = ceil(`N')",
  "    }",
  "    return scalar power   = `power'",
  "    return scalar N       = `N'",
  "    return scalar alpha   = `alpha'",
  "    return scalar stddiff = `stddiff'",
  "end"
)

usermethod_superlogrank <- c(
  "program power_cmd_superlogrank, rclass",
  "    version 19",
  "    syntax [anything(name=s1)], ONESIDed ///",
  "        [ HRatio(real 0.5) hr0(real 1) WDProb(real 0) NRATio(real 1) ///",
  "          SCHoenfeld Alpha(real 0.05) Power(real 0.8) NFRACtional ]",
  "    if (\"`s1'\" != \"\") {",
  "        confirm number `s1'",
  "        assert (`s1' >= 0) & (`s1' < 1)",
  "    }",
  "    else {",
  "        local s1 = 0",
  "    }",
  "    assert (`hratio' > 0)",
  "    assert (`hr0' > 0)",
  "    assert (`nratio' > 0)",
  "    assert (`wdprob' >= 0) & (`wdprob' < 1)",
  "    assert (`alpha' > 0) & (`alpha' < 1)",
  "    assert (`power' > 0) & (`power' < 1)",
  "    tempname zalpha zbeta Dratio lhs rhs E s2 prE N N1 N2",
  "    scalar `zalpha' = invnormal(1 - `alpha')",
  "    scalar `zbeta' = invnormal(`power')",
  "    scalar `Dratio' = `hratio' / `hr0'",
  "    scalar `lhs' = (`zalpha' + `zbeta')^2 / `nratio'",
  "    if (\"`schoenfeld'\" != \"\") {",
  "        scalar `rhs' = ((`nratio' + 1) / log(`Dratio'))^2",
  "    }",
  "    else {",
  "        scalar `rhs' = ((`nratio' * `Dratio' + 1) / (`Dratio' - 1))^2",
  "    }",
  "    scalar `E' = `lhs' * `rhs'",
  "    scalar `s2' = `s1'^`hratio'",
  "    scalar `prE' = 1 - (`s1' + `nratio' * `s2') / (`nratio' + 1)",
  "    scalar `N' = `E' / (`prE' * (1 - `wdprob'))",
  "    scalar `N1' = `N' / (`nratio' + 1)",
  "    scalar `N2' = `N' * `nratio' / (`nratio' + 1)",
  "    if (\"`nfractional'\" == \"\") {",
  "        scalar `E' = ceil(`E')",
  "        scalar `N1' = ceil(`N1')",
  "        scalar `N2' = ceil(`N2')",
  "        scalar `N' = `N1' + `N2'",
  "    }",
  "    return scalar E = `E'",
  "    return scalar N = `N'",
  "    return scalar N1 = `N1'",
  "    return scalar N2 = `N2'",
  "    return scalar hratio = `hratio'",
  "    return scalar hr0 = `hr0'",
  "    return scalar nratio = `nratio'",
  "    return scalar s1 = `s1'",
  "    return scalar s2 = `s2'",
  "    return scalar Pr_E = `prE'",
  "    return scalar Pr_w = `wdprob'",
  "    return scalar alpha = `alpha'",
  "    return scalar power = `power'",
  "    return scalar nfractional = (\"`nfractional'\" != \"\")",
  "    if (`Dratio' > 1) {",
  "        return local direction = \"upper\"",
  "    }",
  "    else {",
  "        return local direction = \"lower\"",
  "    }",
  "    return local endpoint = \"survival\"",
  "end"
)

usermethod_superlogrank_parse <- c(
  "program power_cmd_superlogrank_parse, sclass",
  "    version 19",
  "    syntax [anything(name=s1)], [WDProb(string) NRATio(string) SCHoenfeld *]",
  "    local diparam hratio hr0",
  "    local grparam HR{sub:a} HR{sub:0}",
  "    if (\"`nratio'\" != \"\") {",
  "        local diparam `diparam' nratio",
  "        local grparam `grparam' N{sub:2}/N{sub:1}",
  "    }",
  "    if (\"`s1'\" != \"\") {",
  "        local diparam `diparam' s1 s2 Pr_E",
  "        local grparam `grparam' S{sub:1}(T) S{sub:2}(T) p{sub:E}",
  "    }",
  "    if (\"`wdprob'\" != \"\") {",
  "        local diparam `diparam' Pr_w",
  "        local grparam `grparam' p{sub:w}",
  "    }",
  "    sreturn clear",
  "    local suptest = \"Log-rank test for substantial superiority\"",
  "    if (\"`schoenfeld'\" == \"\") {",
  "        local testtype \"Freedman\"",
  "    }",
  "    else {",
  "        local testtype \"Schoenfeld\"",
  "    }",
  "    sreturn local pss_subtitle = \"`suptest', `testtype' method\"",
  "    sreturn local pss_title \"for two-sample comparison of survivor functions\"",
  "    sreturn local pss_colnames `diparam'",
  "    sreturn local pss_colgrsymbols `grparam'",
  "end"
)

usermethod_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_TEST=" r(test)', prefix),
    sprintf('display "%s_EFFECT=" r(effect)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_EFFPARAM=" %%16.12g r(effparam)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_HRATIO=" %%16.12g r(hratio)', prefix),
    sprintf('display "%s_HR0=" %%16.12g r(hr0)', prefix),
    sprintf('display "%s_STDDIFF=" %%16.12g r(stddiff)', prefix),
    sprintf('display "%s_NRATIO=" %%16.12g r(nratio)', prefix),
    sprintf('display "%s_PRE=" %%16.12g r(Pr_E)', prefix),
    sprintf('display "%s_PRW=" %%16.12g r(Pr_w)', prefix),
    sprintf('display "%s_S1=" %%16.12g r(s1)', prefix),
    sprintf('display "%s_S2=" %%16.12g r(s2)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_E_FIXED=" %%16.12g r(E_fixed)', prefix),
    sprintf('display "%s_E_MAX=" %%16.12g r(E_max)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    sprintf('display "%s_N1_MAX=" %%16.12g r(N1_max)', prefix),
    sprintf('display "%s_N2_MAX=" %%16.12g r(N2_max)', prefix),
    extras
  )
}

test_that("gsdesign usermethod: quick-start myztest with default two looks", {
  res <- run_manual_example(c(
    usermethod_myztest,
    usermethod_tags("gsdesign myztest, stddiff(0.7)", "M1")
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for myztest")
  expect_manual_output_match(res, "^\\s*Two-sided test\\s*$")
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "H0\\s*=\\s*16\\.96")
  expect_manual_output_match(res, "Ha\\s*=\\s*15\\.06")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0078")
  expect_manual_output_match(res, "N fixed\\s*=\\s*17")
  expect_manual_output_match(res, "N max\\s*=\\s*17")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "-2.7965", "2.7965", "0.0052", "9")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9774", "1.9774", "0.0480", "17")))
  expect_manual_text_match(res, "Requested information fraction not\\s+attained\\.")
  expect_identical(manual_tag(res, "M1_METHOD"), "myztest")
  expect_equal(manual_num(res, "M1_STDDIFF"), 0.7)
  expect_equal(manual_num(res, "M1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "M1_POWER"), 0.8)
  expect_equal(manual_num(res, "M1_NLOOKS"), 2)
  expect_equal(manual_num(res, "M1_STOP"), 1)
  expect_equal(manual_num(res, "M1_ONESIDED"), 0)
  expect_identical(manual_tag(res, "M1_DIRECTION"), "two-sided")
  expect_identical(manual_tag(res, "M1_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "M1_ESS0"), 16.96, tolerance = 0.01)
  expect_equal(manual_num(res, "M1_ESS1"), 15.06, tolerance = 0.01)
  expect_equal(manual_num(res, "M1_INFO_RATIO"), 1.0078, tolerance = 5e-4)
  expect_equal(manual_num(res, "M1_N_FIXED"), 17)
  expect_equal(manual_num(res, "M1_N_MAX"), 17)
  expect_equal(manual_num(res, "M1_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

test_that("gsdesign usermethod: myztest with Wang-Tsiatis efficacy and O'Brien-Fleming futility", {
  res <- run_manual_example(c(
    usermethod_myztest,
    usermethod_tags(
      "gsdesign myztest, stddiff(0.7) efficacy(wtsiatis(0.25)) futility(obfleming) nlooks(4) graphbounds",
      "M2"
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for myztest")
  expect_manual_output_match(res, "Two-sided test")
  expect_manual_output_match(res, "Efficacy:\\s*Wang.*Tsiatis,\\s*Delta = 0\\.2500")
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*nonbinding")
  expect_manual_output_match(res, "H0\\s*=\\s*12\\.56")
  expect_manual_output_match(res, "Ha\\s*=\\s*14\\.09")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2141")
  expect_manual_output_match(res, "N fixed\\s*=\\s*17")
  expect_manual_output_match(res, "N max\\s*=\\s*20")
  rows <- list(
    c("0.25", "-2.9887", "2.9887", "0.0028", ".", ".", "."),
    c("0.50", "-2.5132", "2.5132", "0.0120", "-0.8059", "0.8059", "0.4203"),
    c("0.75", "-2.2709", "2.2709", "0.0232", "-1.5492", "1.5492", "0.1213"),
    c("1.00", "-2.1133", "2.1133", "0.0346", "-2.1133", "2.1133", "0.0346")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_manual_output_match(res, manual_gs_row_regex(1, c("5")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("10")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("15")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("20")))
  expect_identical(manual_tag(res, "M2_EFFBND"), "wtsiatis")
  expect_equal(manual_num(res, "M2_EFFPARAM"), 0.25)
  expect_identical(manual_tag(res, "M2_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "M2_NLOOKS"), 4)
  expect_equal(manual_num(res, "M2_STOP"), 2)
  expect_equal(manual_num(res, "M2_BINDING"), 0)
  expect_equal(manual_num(res, "M2_ESS0"), 12.56, tolerance = 0.01)
  expect_equal(manual_num(res, "M2_ESS1"), 14.09, tolerance = 0.01)
  expect_equal(manual_num(res, "M2_INFO_RATIO"), 1.2141, tolerance = 5e-4)
  expect_equal(manual_num(res, "M2_N_FIXED"), 17)
  expect_equal(manual_num(res, "M2_N_MAX"), 20)
})

test_that("gsdesign usermethod: power logrank and power superlogrank sanity checks", {
  res_lr <- run_manual_example(c(
    "power logrank 0.83, hratio(0.8) wdprob(0.12) nratio(1.5) schoenfeld onesided alpha(0.025) power(0.9)",
    'display "P1_E=" %16.12g r(E)',
    'display "P1_N=" %16.12g r(N)',
    'display "P1_N1=" %16.12g r(N1)',
    'display "P1_N2=" %16.12g r(N2)'
  ))
  expect_identical(res_lr$status, 0L, info = res_lr$output)
  expect_equal(manual_num(res_lr, "P1_E"), 880)
  expect_equal(manual_num(res_lr, "P1_N"), 6614)
  expect_equal(manual_num(res_lr, "P1_N1"), 2646)
  expect_equal(manual_num(res_lr, "P1_N2"), 3968)
  expect_manual_output_match(res_lr, "6,614")

  res_slr <- run_manual_example(c(
    usermethod_superlogrank,
    "power superlogrank 0.83, hratio(0.8) wdprob(0.12) nratio(1.5) schoenfeld onesided alpha(0.025) power(0.9)",
    'display "P2_E=" %16.12g r(E)',
    'display "P2_N=" %16.12g r(N)',
    'display "P2_N1=" %16.12g r(N1)',
    'display "P2_N2=" %16.12g r(N2)'
  ))
  expect_identical(res_slr$status, 0L, info = res_slr$output)
  expect_equal(manual_num(res_slr, "P2_E"), 880)
  expect_equal(manual_num(res_slr, "P2_N"), 6614)
  expect_equal(manual_num(res_slr, "P2_N1"), 2646)
  expect_equal(manual_num(res_slr, "P2_N2"), 3968)
  expect_manual_output_match(res_slr, "6,614")
})

test_that("gsdesign usermethod: superlogrank PROFISCOV design without censoring", {
  res <- run_manual_example(c(
    usermethod_superlogrank,
    usermethod_tags(
      "gsdesign superlogrank, hratio(0.4) hr0(0.7) onesided alpha(0.025) power(0.9) efficacy(hsdecani(-4)) futility(hsdecani(-4)) information(0.4 1)",
      "S1"
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for superlogrank")
  expect_manual_output_match(res, "One-sided test")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*gamma = -4\\.0000")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -4\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(lower one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*1\\.0000")
  expect_manual_output_match(res, "H0\\s*=\\s*113\\.41")
  expect_manual_output_match(res, "Ha\\s*=\\s*126\\.11")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0142")
  expect_manual_output_match(res, "E fixed\\s*=\\s*142")
  expect_manual_output_match(res, "N fixed\\s*=\\s*142")
  expect_manual_output_match(res, "N max\\s*=\\s*144")
  expect_manual_output_match(res, "N1 max\\s*=\\s*72")
  expect_manual_output_match(res, "N2 max\\s*=\\s*72")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*-1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.40", "-2.9037", "0.0018", "0.3739", "0.6457", "58")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9753", "0.0241", "-1.9753", "0.0241", "144")))
  expect_manual_output_no_match(res, "hr0\\s*=")
  expect_identical(manual_tag(res, "S1_METHOD"), "superlogrank")
  expect_equal(manual_num(res, "S1_HRATIO"), 0.4)
  expect_equal(manual_num(res, "S1_HR0"), 0.7)
  expect_equal(manual_num(res, "S1_ALPHA"), 0.025)
  expect_equal(manual_num(res, "S1_POWER"), 0.9)
  expect_equal(manual_num(res, "S1_ONESIDED"), 1)
  expect_identical(manual_tag(res, "S1_DIRECTION"), "lower")
  expect_identical(manual_tag(res, "S1_EFFBND"), "hsdecani")
  expect_identical(manual_tag(res, "S1_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "S1_EFFPARAM"), -4)
  expect_equal(manual_num(res, "S1_FUTPARAM"), -4)
  expect_equal(manual_num(res, "S1_NLOOKS"), 2)
  expect_equal(manual_num(res, "S1_STOP"), 2)
  expect_equal(manual_num(res, "S1_BINDING"), 0)
  expect_equal(manual_num(res, "S1_S1"), 0)
  expect_equal(manual_num(res, "S1_S2"), 0)
  expect_equal(manual_num(res, "S1_PRE"), 1)
  expect_equal(manual_num(res, "S1_ESS0"), 113.41, tolerance = 0.01)
  expect_equal(manual_num(res, "S1_ESS1"), 126.11, tolerance = 0.01)
  expect_equal(manual_num(res, "S1_INFO_RATIO"), 1.0142, tolerance = 5e-4)
  expect_equal(manual_num(res, "S1_E_FIXED"), 142)
  expect_equal(manual_num(res, "S1_E_MAX"), 144)
  expect_equal(manual_num(res, "S1_N_FIXED"), 142)
  expect_equal(manual_num(res, "S1_N_MAX"), 144)
  expect_equal(manual_num(res, "S1_N1_MAX"), 72)
  expect_equal(manual_num(res, "S1_N2_MAX"), 72)
})

test_that("gsdesign usermethod: superlogrank PROFISCOV design with censoring and withdrawal", {
  res <- run_manual_example(c(
    usermethod_superlogrank,
    usermethod_tags(
      "gsdesign superlogrank 0.99, hratio(0.4) hr0(0.7) wdprob(0.1) onesided alpha(0.025) power(0.9) efficacy(hsdecani(-4)) futility(hsdecani(-4)) information(0.4 1) graphbounds",
      "S2"
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for superlogrank")
  expect_manual_output_match(res, "Censoring and withdrawal:")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.9900")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.9960")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.0070")
  expect_manual_output_match(res, "Pr_w\\s*=\\s*0\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*113\\.41")
  expect_manual_output_match(res, "Ha\\s*=\\s*126\\.11")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0142")
  expect_manual_output_match(res, "E fixed\\s*=\\s*142")
  expect_manual_output_match(res, "N fixed\\s*=\\s*22,?404")
  expect_manual_output_match(res, "N max\\s*=\\s*22,?722")
  expect_manual_output_match(res, "N1 max\\s*=\\s*11,?361")
  expect_manual_output_match(res, "N2 max\\s*=\\s*11,?361")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.40", "-2.9037", "0.0018", "0.3739", "0.6457", "58")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9753", "0.0241", "-1.9753", "0.0241", "144")))
  # Before power_cmd_superlogrank_parse is defined, hr0 is not printed in the header.
  expect_manual_output_no_match(res, "hr0\\s*=")
  expect_equal(manual_num(res, "S2_S1"), 0.99)
  expect_equal(manual_num(res, "S2_S2"), 0.9960, tolerance = 5e-5)
  expect_equal(manual_num(res, "S2_PRE"), 0.0070, tolerance = 5e-5)
  expect_equal(manual_num(res, "S2_PRW"), 0.1)
  expect_equal(manual_num(res, "S2_ESS0"), 113.41, tolerance = 0.01)
  expect_equal(manual_num(res, "S2_ESS1"), 126.11, tolerance = 0.01)
  expect_equal(manual_num(res, "S2_E_FIXED"), 142)
  expect_equal(manual_num(res, "S2_E_MAX"), 144)
  expect_equal(manual_num(res, "S2_N_FIXED"), 22404)
  expect_equal(manual_num(res, "S2_N_MAX"), 22722)
  expect_equal(manual_num(res, "S2_N1_MAX"), 11361)
  expect_equal(manual_num(res, "S2_N2_MAX"), 11361)
})

test_that("gsdesign usermethod: parser customizes superlogrank title and parameters", {
  res <- run_manual_example(c(
    usermethod_superlogrank,
    usermethod_superlogrank_parse,
    usermethod_tags(
      "gsdesign superlogrank 0.99, hratio(0.4) hr0(0.7) wdprob(0.1) onesided alpha(0.025) power(0.9) efficacy(hsdecani(-4)) futility(hsdecani(-4)) information(0.4 1) graphbounds",
      "P"
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for two-sample comparison of survivor functions")
  expect_manual_output_match(res, "Log-rank test for substantial superiority, Freedman method")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.4000")
  expect_manual_output_match(res, "hr0\\s*=\\s*0\\.7000")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.9900")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.9960")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.0070")
  expect_manual_output_match(res, "Pr_w\\s*=\\s*0\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*113\\.41")
  expect_manual_output_match(res, "Ha\\s*=\\s*126\\.11")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0142")
  expect_manual_output_match(res, "E fixed\\s*=\\s*142")
  expect_manual_output_match(res, "N fixed\\s*=\\s*22,?404")
  expect_manual_output_match(res, "N max\\s*=\\s*22,?722")
  expect_manual_output_match(res, "N1 max\\s*=\\s*11,?361")
  expect_manual_output_match(res, "N2 max\\s*=\\s*11,?361")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.40", "-2.9037", "0.0018", "0.3739", "0.6457", "58")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9753", "0.0241", "-1.9753", "0.0241", "144")))
  expect_equal(manual_num(res, "P_HRATIO"), 0.4)
  expect_equal(manual_num(res, "P_HR0"), 0.7)
  expect_equal(manual_num(res, "P_N_FIXED"), 22404)
  expect_equal(manual_num(res, "P_N_MAX"), 22722)
  expect_equal(manual_num(res, "P_ESS0"), 113.41, tolerance = 0.01)
  expect_equal(manual_num(res, "P_ESS1"), 126.11, tolerance = 0.01)
})

test_that("gsdesign usermethod: parser handles schoenfeld subtitle and nratio() column", {
  res <- run_manual_example(c(
    usermethod_superlogrank,
    usermethod_superlogrank_parse,
    usermethod_tags(
      "gsdesign superlogrank 0.83, hratio(0.8) hr0(1) wdprob(0.12) nratio(1.5) schoenfeld onesided alpha(0.025) power(0.9) efficacy(hsdecani(-4)) information(0.4 1)",
      "PS"
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log-rank test for substantial superiority, Schoenfeld method")
  expect_manual_output_match(res, "nratio\\s*=\\s*1\\.5000")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "hr0\\s*=\\s*1\\.0000")
  expect_equal(manual_num(res, "PS_NRATIO"), 1.5)
  expect_equal(manual_num(res, "PS_E_FIXED"), 880)
  expect_equal(manual_num(res, "PS_N_FIXED"), 6614)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign usermethod oracle: myztest fixed N and classical bounds solved independently", {
  n <- function(stddiff, alpha = 0.05, power = 0.8) {
    ((qnorm(power) + qnorm(1 - alpha / 2)) / stddiff)^2
  }
  expect_equal(ceiling(n(0.7)), 17)

  t2 <- c(0.5, 1)
  o2 <- manual_classical_efficacy(t2, 0, 0.05, 0.8, two_sided = TRUE)
  expect_equal(o2$bounds, c(2.7965, 1.9774), tolerance = 5e-4)
  expect_equal(o2$info_ratio, 1.0078, tolerance = 5e-4)
  expect_equal(ceiling(n(0.7) * o2$info_ratio), 17)

  t4 <- (1:4) / 4
  d <- manual_classical_design(t4, delta_e = 0.25, delta_f = 0,
                               alpha = 0.05, power = 0.8,
                               two_sided = TRUE, binding = FALSE)
  expect_equal(d$info_ratio, 1.2141, tolerance = 5e-4)
  expect_equal(d$eff, c(2.9887, 2.5132, 2.2709, 2.1133), tolerance = 5e-4)
  expect_lt(d$fut[1], 0)
  expect_equal(d$fut[2:4], c(0.8059, 1.5492, 2.1133), tolerance = 5e-4)
  expect_equal(ceiling(n(0.7) * d$info_ratio), 20)
})

test_that("gsdesign usermethod oracle: superlogrank substantial-superiority events and bounds solved independently", {
  # Freedman formula with superiority margin hr0 = 0.7, hratio = 0.4, nratio = 1.
  Dratio <- 0.4 / 0.7
  zsum <- qnorm(0.975) + qnorm(0.9)
  E <- (zsum^2) * ((Dratio + 1) / (Dratio - 1))^2
  expect_equal(E, 141.2665, tolerance = 0.01)
  expect_equal(ceiling(E), 142)

  t2 <- c(0.4, 1)
  d <- manual_es_design(t2, eff_kind = "hsdecani", fut_kind = "hsdecani",
                        alpha = 0.025, power = 0.9, two_sided = FALSE,
                        binding = FALSE, eff_gamma = -4, fut_gamma = -4)
  expect_equal(-d$eff, c(-2.9037, -1.9753), tolerance = 5e-4)
  expect_equal(-d$fut, c(0.3739, -1.9753), tolerance = 5e-4)
  expect_equal(d$info_ratio, 1.0142, tolerance = 5e-4)
  expect_equal(2 * ceiling(E * d$info_ratio / 2), 144)

  # Censoring: s1 = 0.99, s2 = s1^0.4, Pr_E = 1 - mean survival.
  s1 <- 0.99
  s2 <- s1^0.4
  prE <- 1 - (s1 + s2) / 2
  expect_equal(s2, 0.9960, tolerance = 5e-5)
  expect_equal(prE, 0.0070, tolerance = 5e-5)
  expect_equal(2 * ceiling(E / (prE * 0.9) / 2), 22404)
})

test_that("gsdesign usermethod oracle: superlogrank Schoenfeld sanity check", {
  # power logrank 0.83, hratio(0.8) wdprob(0.12) nratio(1.5) schoenfeld
  # onesided alpha(0.025) power(0.9)
  Dratio <- 0.8
  zsum <- qnorm(0.975) + qnorm(0.9)
  E <- (zsum^2 / 1.5) * ((2.5 / log(Dratio))^2)
  expect_equal(E, 879.2579, tolerance = 0.01)
  expect_equal(ceiling(E), 880)
  s1 <- 0.83
  s2 <- s1^0.8
  prE <- 1 - (s1 + 1.5 * s2) / 2.5
  expect_equal(s2, 0.8615, tolerance = 5e-5)
  expect_equal(prE, 0.1511, tolerance = 5e-5)
  N <- E / (prE * 0.88)
  expect_equal(ceiling(N), 6613)
  N1 <- ceiling(N / 2.5)
  N2 <- ceiling(N * 1.5 / 2.5)
  expect_equal(N1, 2646)
  expect_equal(N2, 3968)
  expect_equal(N1 + N2, 6614)
})
