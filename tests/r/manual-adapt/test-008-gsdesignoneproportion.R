# Stata 19 Adaptive Designs Reference Manual — gsdesign oneproportion
# https://www.stata.com/manuals/adaptgsdesignoneproportion.pdf
#
# Examples 1-3: one-sided score-test designs with Pocock efficacy, error-spending
# O'Brien-Fleming efficacy plus Hwang-Shih-de Cani futility at uneven looks, and
# futility-only stopping with the final efficacy bound at the fixed critical value.

oneprop_row <- function(look, vals) {
  paste0("^\\s*", look, "\\s+", paste(vapply(vals, function(v) {
    v <- gsub("([.])", "\\\\.", v)
    v <- gsub("-", "\\-", v)
    v
  }, character(1)), collapse = "\\s+"))
}

oneprop_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_TEST=" r(test)', prefix),
    sprintf('display "%s_ALPHA=" r(alpha)', prefix),
    sprintf('display "%s_BETA=" r(beta)', prefix),
    sprintf('display "%s_POWER=" r(power)', prefix),
    sprintf('display "%s_NLOOKS=" r(nlooks)', prefix),
    sprintf('display "%s_STOP=" r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" r(onesided)', prefix),
    sprintf('display "%s_BINDING=" r(binding)', prefix),
    sprintf('display "%s_CONTINUITY=" r(continuity)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" r(futparam)', prefix),
    sprintf('display "%s_DELTA=" r(delta)', prefix),
    sprintf('display "%s_DIFF=" r(diff)', prefix),
    sprintf('display "%s_P0=" r(p0)', prefix),
    sprintf('display "%s_PA=" r(pa)', prefix),
    sprintf('display "%s_INFO_RATIO=" r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" r(N_max)', prefix),
    extras
  )
}

test_that("gsdesign oneproportion: example 1 score test with Pocock efficacy", {
  res <- run_manual_example(oneprop_tags(
    "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided efficacy(pocock)",
    "E1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample proportion test")
  expect_manual_output_match(res, "^\\s*Score z test\\s*$")
  expect_manual_output_match(res, "H0: p = p0 versus Ha: p > p0")
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0610")
  expect_manual_output_match(res, "p0\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "pa\\s*=\\s*0\\.1110")
  expect_manual_output_match(res, "H0\\s*=\\s*202\\.50")
  expect_manual_output_match(res, "Ha\\s*=\\s*143\\.78")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1001")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*204")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  expect_manual_output_match(res, oneprop_row(1, c("0.50", "2.1783", "0.0147", "102")))
  expect_manual_output_match(res, oneprop_row(2, c("1.00", "2.1783", "0.0147", "204")))
  expect_identical(manual_tag(res, "E1_METHOD"), "oneproportion")
  expect_identical(manual_tag(res, "E1_TEST"), "score")
  expect_equal(manual_num(res, "E1_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E1_POWER"), 0.9)
  expect_equal(manual_num(res, "E1_BETA"), 0.1)
  expect_equal(manual_num(res, "E1_DELTA"), 0.061)
  expect_equal(manual_num(res, "E1_P0"), 0.05)
  expect_equal(manual_num(res, "E1_PA"), 0.111)
  expect_equal(manual_num(res, "E1_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "upper")
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_NLOOKS"), 2)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_BINDING"), 0)
  expect_equal(manual_num(res, "E1_CONTINUITY"), 0)
  expect_equal(manual_num(res, "E1_ESS0"), 202.50, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 143.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.1001, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_N_FIXED"), 186)
  expect_equal(manual_num(res, "E1_N_MAX"), 204)
  expect_equal(manual_num(res, "E1_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

test_that("gsdesign oneproportion: example 2 error-spending efficacy and futility at uneven looks", {
  res <- run_manual_example(oneprop_tags(
    "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided efficacy(errobfleming) futility(hsdecani(-3)) information(50 75 90 100) graphbounds",
    "E2"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Score z test")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -3\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0610")
  expect_manual_output_match(res, "p0\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "pa\\s*=\\s*0\\.1110")
  expect_manual_output_match(res, "H0\\s*=\\s*124\\.28")
  expect_manual_output_match(res, "Ha\\s*=\\s*147\\.09")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0852")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*201")
  rows <- list(
    c("0.50", "2.9626", "0.0015", "0.2963", "0.3835", "101"),
    c("0.75", "2.3590", "0.0092", "1.1477", "0.1255", "151"),
    c("0.90", "2.1649", "0.0152", "1.6551", "0.0490", "181"),
    c("1.00", "2.0731", "0.0191", "2.0731", "0.0191", "201")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, oneprop_row(i, rows[[i]]))
  }
  expect_identical(manual_tag(res, "E2_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E2_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E2_FUTPARAM"), -3)
  expect_equal(manual_num(res, "E2_NLOOKS"), 4)
  expect_equal(manual_num(res, "E2_STOP"), 2)
  expect_equal(manual_num(res, "E2_BINDING"), 0)
  expect_equal(manual_num(res, "E2_ESS0"), 124.28, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 147.09, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0852, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_N_FIXED"), 186)
  expect_equal(manual_num(res, "E2_N_MAX"), 201)
})

test_that("gsdesign oneproportion: example 3 futility-only stopping and aspent_nofstop matrix", {
  res <- run_manual_example(c(
    oneprop_tags(
      "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided futility(hsdecani(-3)) information(50 75 90 100) graphbounds",
      "E3",
      'matlist r(aspent_nofstop), format(%50.3g)'
    )
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Score z test")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -3\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "H0\\s*=\\s*123\\.48")
  expect_manual_output_match(res, "Ha\\s*=\\s*197\\.78")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0658")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*198")
  # First three looks have no efficacy critical value, only futility bounds.
  expect_manual_output_match(res, paste0("^\\s*1\\s+0\\.50\\s+0\\.2748\\s+0\\.3917\\s+99\\s*$"))
  expect_manual_output_match(res, paste0("^\\s*2\\s+0\\.75\\s+1\\.1214\\s+0\\.1311\\s+148\\s*$"))
  expect_manual_output_match(res, paste0("^\\s*3\\s+0\\.90\\s+1\\.6221\\s+0\\.0524\\s+178\\s*$"))
  expect_manual_output_match(res, oneprop_row(4, c("1.00", "1.9600", "0.0250", "1.9600", "0.0250", "198")))
  expect_manual_output_match(res, "Look\\s+4\\s+\\.025")
  expect_identical(manual_tag(res, "E3_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E3_FUTPARAM"), -3)
  expect_equal(manual_num(res, "E3_NLOOKS"), 4)
  expect_equal(manual_num(res, "E3_STOP"), 0)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_equal(manual_num(res, "E3_ESS0"), 123.48, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 197.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0658, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_N_FIXED"), 186)
  expect_equal(manual_num(res, "E3_N_MAX"), 198)
  expect_equal(manual_num(res, "E3_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign oneproportion oracle: example 1 score fixed sample size and Pocock bounds", {
  p0 <- 0.05
  pa <- 0.111
  n <- (qnorm(0.975) * sqrt(p0 * (1 - p0)) +
          qnorm(0.9) * sqrt(pa * (1 - pa)))^2 / (pa - p0)^2
  expect_equal(n, 185.0228, tolerance = 0.01)
  expect_equal(ceiling(n), 186)

  o <- manual_classical_efficacy(c(0.5, 1), 0.5, 0.025, 0.9, two_sided = FALSE)
  expect_equal(o$bounds, rep(2.1783, 2), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.1001, tolerance = 5e-4)
  expect_equal(ceiling(n * o$info_ratio), 204)
})

test_that("gsdesign oneproportion oracle: example 2 error-spending efficacy bounds", {
  t4 <- c(50, 75, 90, 100) / 100
  es <- manual_es_efficacy(t4, "obfleming", 0.025, 0.9, two_sided = FALSE)
  expect_equal(es$bounds, c(2.9626, 2.3590, 2.1649, 2.0731), tolerance = 5e-4)
  expect_lt(es$info_ratio, 1.0852)
})

test_that("gsdesign oneproportion oracle: example 3 futility-only final bound is the fixed critical value", {
  expect_equal(qnorm(1 - 0.025), 1.959964, tolerance = 1e-6)
  expect_equal(2 * pnorm(-1.959964), 0.05, tolerance = 1e-6)
  # Futility-only design spends all alpha at the final look: upper tail at 1.959964 is 0.025.
  expect_equal(1 - pnorm(qnorm(0.975)), 0.025, tolerance = 1e-6)
})
