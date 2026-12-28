# Stata 19 Adaptive Designs Reference Manual — gsdesign onemean
# https://www.stata.com/manuals/adaptgsdesignonemean.pdf
#
# Examples 1-3: one-sided one-sample mean designs with known SD (z test),
# unknown SD (t test), and Pocock efficacy plus nonbinding Wang-Tsiatis
# futility bounds.

onemean_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_KNOWNSD=" %%16.12g r(knownsd)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_DELTA=" %%16.12g r(delta)', prefix),
    sprintf('display "%s_DIFF=" %%16.12g r(diff)', prefix),
    sprintf('display "%s_M0=" %%16.12g r(m0)', prefix),
    sprintf('display "%s_MA=" %%16.12g r(ma)', prefix),
    sprintf('display "%s_SD=" %%16.12g r(sd)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    extras
  )
}

test_that("gsdesign onemean: example 1 known SD Pocock design with four looks", {
  res <- run_manual_example(onemean_tags(
    "gsdesign onemean 0 0.49, sd(1.1) knownsd alpha(0.025) efficacy(pocock) nlooks(4) onesided graphbounds",
    "E1"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample mean test")
  expect_manual_output_match(res, "^\\s*z test\\s*$")
  expect_manual_output_match(res, "H0: m = m0 versus Ha: m > m0")
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.4455")
  expect_manual_output_match(res, "m0\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "ma\\s*=\\s*0\\.4900")
  expect_manual_output_match(res, "sd\\s*=\\s*1\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*47\\.45")
  expect_manual_output_match(res, "Ha\\s*=\\s*32\\.02")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2025")
  expect_manual_output_match(res, "N fixed\\s*=\\s*40")
  expect_manual_output_match(res, "N max\\s*=\\s*48")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  fracs <- c("0.25", "0.50", "0.75", "1.00")
  ns <- c("12", "24", "36", "48")
  for (i in 1:4) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(fracs[i], "2.3613", "0.0091", ns[i])))
  }
  expect_identical(manual_tag(res, "E1_METHOD"), "onemean")
  expect_equal(manual_num(res, "E1_KNOWNSD"), 1)
  expect_equal(manual_num(res, "E1_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "upper")
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_NLOOKS"), 4)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_BINDING"), 0)
  expect_equal(manual_num(res, "E1_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E1_POWER"), 0.8)
  expect_equal(manual_num(res, "E1_BETA"), 0.2)
  expect_equal(manual_num(res, "E1_DELTA"), 0.4455, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_M0"), 0)
  expect_equal(manual_num(res, "E1_MA"), 0.49)
  expect_equal(manual_num(res, "E1_SD"), 1.1)
  expect_equal(manual_num(res, "E1_ESS0"), 47.45, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 32.02, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.2025, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_N_FIXED"), 40)
  expect_equal(manual_num(res, "E1_N_MAX"), 48)
  expect_equal(manual_num(res, "E1_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

test_that("gsdesign onemean: example 2 unknown SD diff() specification", {
  res <- run_manual_example(onemean_tags(
    "gsdesign onemean, diff(0.49) sd(1.1) alpha(0.025) efficacy(pocock) nlooks(4) onesided",
    "E2"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample mean test")
  expect_manual_output_match(res, "^\\s*t test\\s*$")
  expect_manual_output_match(res, "H0: m = m0 versus Ha: m > m0")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.4455")
  expect_manual_output_match(res, "m0\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "ma\\s*=\\s*0\\.4900")
  expect_manual_output_match(res, "diff\\s*=\\s*0\\.4900")
  expect_manual_output_match(res, "sd\\s*=\\s*1\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*49\\.44")
  expect_manual_output_match(res, "Ha\\s*=\\s*33\\.48")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2025")
  expect_manual_output_match(res, "N fixed\\s*=\\s*42")
  expect_manual_output_match(res, "N max\\s*=\\s*50")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  fracs <- c("0.25", "0.50", "0.75", "1.00")
  ns <- c("13", "25", "38", "50")
  for (i in 1:4) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(fracs[i], "2.3613", "0.0091", ns[i])))
  }
  expect_manual_text_match(res, "Requested information fraction not\\s+attained\\.")
  expect_equal(manual_num(res, "E2_KNOWNSD"), 0)
  expect_equal(manual_num(res, "E2_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E2_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E2_DELTA"), 0.4455, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_DIFF"), 0.49)
  expect_equal(manual_num(res, "E2_MA"), 0.49)
  expect_equal(manual_num(res, "E2_ESS0"), 49.44, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 33.48, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.2025, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_N_FIXED"), 42)
  expect_equal(manual_num(res, "E2_N_MAX"), 50)
})

test_that("gsdesign onemean: example 3 Pocock efficacy and nonbinding Wang-Tsiatis futility", {
  res <- run_manual_example(onemean_tags(
    "gsdesign onemean, diff(0.49) sd(1.1) alpha(0.025) efficacy(pocock) futility(wt(0.3)) nlooks(4) onesided graphbounds",
    "E3"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "Futility:\\s*Wang.*Tsiatis,\\s*nonbinding,\\s*Delta = 0\\.3000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.4455")
  expect_manual_output_match(res, "H0\\s*=\\s*23\\.96")
  expect_manual_output_match(res, "Ha\\s*=\\s*37\\.78")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.5281")
  expect_manual_output_match(res, "N fixed\\s*=\\s*42")
  expect_manual_output_match(res, "N max\\s*=\\s*64")
  rows <- list(
    c("0.25", "2.3613", "0.0091", "0.2776", "0.3906", "16"),
    c("0.50", "2.3613", "0.0091", "1.1831", "0.1184", "32"),
    c("0.75", "2.3613", "0.0091", "1.8321", "0.0335", "48"),
    c("1.00", "2.3613", "0.0091", "2.3613", "0.0091", "64")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_equal(manual_num(res, "E3_STOP"), 2)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_identical(manual_tag(res, "E3_FUTBND"), "wtsiatis")
  expect_equal(manual_num(res, "E3_FUTPARAM"), 0.3)
  expect_equal(manual_num(res, "E3_ESS0"), 23.96, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 37.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.5281, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_N_FIXED"), 42)
  expect_equal(manual_num(res, "E3_N_MAX"), 64)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign onemean oracle: fixed sample sizes and Pocock boundaries", {
  delta <- 0.49 / 1.1
  expect_equal(delta, 0.4455, tolerance = 5e-5)

  # Known SD: one-sided z test fixed sample size.
  nz <- ((qnorm(0.975) + qnorm(0.8)) / delta)^2
  expect_equal(nz, 39.555, tolerance = 0.01)
  expect_equal(ceiling(nz), 40)

  # Unknown SD: one-sided one-sample t test fixed sample size.
  nt <- power.t.test(delta = 0.49, sd = 1.1, sig.level = 0.025, power = 0.8,
                     type = "one.sample", alternative = "one.sided")$n
  expect_equal(nt, 41.5166, tolerance = 0.01)
  expect_equal(ceiling(nt), 42)

  o <- manual_classical_efficacy((1:4) / 4, 0.5, 0.025, 0.8, two_sided = FALSE)
  expect_equal(o$bounds, rep(2.3613, 4), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.2025, tolerance = 5e-4)
  expect_equal(ceiling(nz * o$info_ratio), 48)
  expect_equal(ceiling(nt * o$info_ratio), 50)
})

test_that("gsdesign onemean oracle: example 3 Wang-Tsiatis futility solved independently", {
  t4 <- (1:4) / 4
  d <- manual_classical_design(t4, delta_e = 0.5, delta_f = 0.3,
                               alpha = 0.025, power = 0.8,
                               two_sided = FALSE, binding = FALSE)
  expect_equal(d$info_ratio, 1.5281, tolerance = 5e-4)
  expect_equal(d$eff, rep(2.3613, 4), tolerance = 5e-4)
  expect_equal(d$fut, c(0.2776, 1.1831, 1.8321, 2.3613), tolerance = 5e-4)
  nt <- power.t.test(delta = 0.49, sd = 1.1, sig.level = 0.025, power = 0.8,
                     type = "one.sample", alternative = "one.sided")$n
  expect_equal(ceiling(nt * d$info_ratio), 64)
})
