# Stata 19 Base Reference Manual — esize
# https://www.stata.com/manuals/resize.pdf
#
# Examples 1-6 cover two-sample effect sizes by group (depression.dta),
# stratification with the by prefix, bootstrap intervals, unpaired variables
# (fuel.dta), and both immediate esizei forms.

test_that("esize: manual examples 1-6 effect-size output", {
  res <- run_manual_example(
    c(
      'use "depression.dta", clear',
      "esize twosample qu1, by(sex) all",
      "by race, sort: esize twosample qu1, by(sex)",
      'use "depression.dta", clear',
      "set seed 12345",
      "bootstrap r(d) r(g), reps(1000) nodots nowarn: esize twosample qu1, by(sex)",
      'use "fuel.dta", clear',
      "esize unpaired mpg1==mpg2",
      "esizei 30 13 2.74 30 11 2.24",
      "esizei 4 50 4.2317, level(90)"
    ),
    data = c("depression", "fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1.
  expect_manual_output_match(res, "Effect size based on mean comparison")
  expect_manual_output_match(res, "Female =\\s+712")
  expect_manual_output_match(res, "Male =\\s+288")
  expect_manual_output_match(res, "Cohen.s d\\s+-\\.0512417\\s+-\\.1881184\\s+\\.0856607")
  expect_manual_output_match(res, "Hedges.s g\\s+-\\.0512032\\s+-\\.187977\\s+\\.0855963")
  expect_manual_output_match(res, "Glass.s Delta 1\\s+-\\.0517793\\s+-\\.1886587\\s+\\.0851364")
  expect_manual_output_match(res, "Glass.s Delta 2\\s+-\\.0499786\\s+-\\.1868673\\s+\\.086997")
  expect_manual_output_match(res, "Point-biserial r\\s+-\\.0232208\\s+-\\.0849629\\s+\\.0387995")

  # Example 2: by race, sort.
  expect_manual_output_match(res, "-> race = Hispanic")
  expect_manual_output_match(res, "Female =\\s+88")
  expect_manual_output_match(res, "Male =\\s+45")
  expect_manual_output_match(res, "Cohen.s d\\s+-\\.1042883\\s+-\\.463503\\s+\\.2553235")
  expect_manual_output_match(res, "Hedges.s g\\s+-\\.1036899\\s+-\\.4608434\\s+\\.2538584")
  expect_manual_output_match(res, "-> race = Black")
  expect_manual_output_match(res, "Female =\\s+259")
  expect_manual_output_match(res, "Male =\\s+95")
  expect_manual_output_match(res, "Cohen.s d\\s+-\\.1720681\\s+-\\.4073814\\s+\\.063489")
  expect_manual_output_match(res, "Hedges.s g\\s+-\\.1717011\\s+-\\.4065127\\s+\\.0633536")
  expect_manual_output_match(res, "-> race = White")
  expect_manual_output_match(res, "Female =\\s+365")
  expect_manual_output_match(res, "Male =\\s+148")
  expect_manual_output_match(res, "Cohen.s d\\s+\\.0479511\\s+-\\.1430932\\s+\\.2389486")
  expect_manual_output_match(res, "Hedges.s g\\s+\\.0478807\\s+-\\.1428831\\s+\\.2385977")

  # Example 3: bootstrap confidence intervals.
  expect_manual_output_match(res, "Bootstrap results\\s+Number of obs\\s*=\\s*1,000")
  expect_manual_output_match(res, "Replications\\s*=\\s*1000")
  # Observed d/g are exact; bootstrap SEs depend on Stata's internal bsample draw path.
  bs1 <- as.numeric(strsplit(trimws(grep("^\\s*_bs_1\\s+", res$lines, value = TRUE)[1]), "\\s+")[[1]][-1])
  bs2 <- as.numeric(strsplit(trimws(grep("^\\s*_bs_2\\s+", res$lines, value = TRUE)[1]), "\\s+")[[1]][-1])
  expect_equal(bs1[1], -0.0512417, tolerance = 1e-6)
  expect_equal(bs2[1], -0.0512032, tolerance = 1e-6)
  expect_equal(bs1[2], 0.0742692, tolerance = 0.15 * 0.0742692)
  expect_equal(bs2[2], 0.0742134, tolerance = 0.15 * 0.0742134)

  # Example 4: unpaired variables.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*24")
  expect_manual_output_match(res, "Cohen.s d\\s+-\\.5829654\\s+-1\\.394934\\s+\\.2416105")
  expect_manual_output_match(res, "Hedges.s g\\s+-\\.5628243\\s+-1\\.34674\\s+\\.2332631")

  # Example 5: immediate two-sample effect sizes.
  expect_manual_output_match(res, "Group 1 =\\s+30")
  expect_manual_output_match(res, "Group 2 =\\s+30")
  expect_manual_output_match(res, "Cohen.s d\\s+\\.7991948\\s+\\.2695509\\s+1\\.322465")
  expect_manual_output_match(res, "Hedges.s g\\s+\\.7888081\\s+\\.2660477\\s+1\\.305277")

  # Example 6: immediate effect sizes for an F test.
  expect_manual_output_match(res, "Effect sizes for linear models")
  expect_manual_output_match(res, "Eta-squared\\s+\\.2529151\\s+\\.0521585\\s+\\.3603621")
  expect_manual_output_match(res, "Epsilon-squared\\s+\\.1931483")
  expect_manual_output_match(res, "Omega-squared\\s+\\.1903049")
})

test_that("esize: R oracle reproduces effect sizes, intervals, and F-test formulas", {
  dep <- as.data.frame(haven::read_dta(manual_data_path("depression")))
  x <- as.numeric(dep$qu1)
  sex <- as.integer(dep$sex)
  x_f <- x[sex == 0]
  x_m <- x[sex == 1]
  n1 <- length(x_f); n2 <- length(x_m)
  expect_equal(c(n1, n2), c(712, 288))

  cohen_d <- function(a, b) {
    m <- length(a) + length(b) - 2
    sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / m)
    (mean(a) - mean(b)) / sp
  }
  hedges_g <- function(a, b) {
    m <- length(a) + length(b) - 2
    log_c <- lgamma(m / 2) - 0.5 * log(m / 2) - lgamma((m - 1) / 2)
    cohen_d(a, b) * exp(log_c)
  }

  d <- cohen_d(x_f, x_m)
  g <- hedges_g(x_f, x_m)
  expect_equal(d, -0.0512417, tolerance = 5e-8)
  expect_equal(g, -0.0512032, tolerance = 5e-8)
  expect_equal((mean(x_f) - mean(x_m)) / sd(x_f), -0.0517793, tolerance = 5e-8)
  expect_equal((mean(x_f) - mean(x_m)) / sd(x_m), -0.0499786, tolerance = 5e-8)

  tt <- t.test(x_f, x_m, var.equal = TRUE)
  t_obs <- as.numeric(tt$statistic)
  df <- as.numeric(tt$parameter)
  r_pb <- t_obs / sqrt(t_obs^2 + df)
  expect_equal(r_pb, -0.0232208, tolerance = 5e-8)

  # Noncentral-t inversion gives the confidence limits for d and r_pb.
  lambda_lo <- uniroot(function(lam) pt(t_obs, df, ncp = lam) - 0.975,
                       c(-100, 0))$root
  lambda_hi <- uniroot(function(lam) pt(t_obs, df, ncp = lam) - 0.025,
                       c(-100, 100))$root
  scale <- sqrt((n1 + n2) / (n1 * n2))
  expect_equal(c(lambda_lo, lambda_hi) * scale,
               c(-0.1881184, 0.0856607), tolerance = 5e-6)
  expect_equal(c(lambda_lo, lambda_hi) / sqrt(c(lambda_lo, lambda_hi)^2 + df),
               c(-0.0849629, 0.0387995), tolerance = 5e-7)

  # Example 2: race-stratified group sizes and Cohen d.
  race <- as.integer(dep$race)
  dep_split <- lapply(sort(unique(race)), function(r) {
    s <- dep[race == r, ]
    xs <- as.numeric(s$qu1)
    gs <- as.integer(s$sex)
    c(n_female = sum(gs == 0), n_male = sum(gs == 1),
      d = cohen_d(xs[gs == 0], xs[gs == 1]))
  })
  dep_split <- do.call(rbind, dep_split)
  expect_equal(unname(dep_split[, "n_female"]), c(88, 259, 365))
  expect_equal(unname(dep_split[, "n_male"]), c(45, 95, 148))
  expect_equal(unname(dep_split[, "d"]),
               c(-0.1042883, -0.1720681, 0.0479511), tolerance = 5e-7)

  # Example 4: unpaired fuel variables.
  fuel <- as.data.frame(haven::read_dta(manual_data_path("fuel")))
  expect_equal(nrow(fuel), 12)
  expect_equal(cohen_d(fuel$mpg1, fuel$mpg2), -0.5829654, tolerance = 5e-7)
  expect_equal(hedges_g(fuel$mpg1, fuel$mpg2), -0.5628243, tolerance = 5e-7)

  # Example 5: immediate summary statistics (mean difference 2, pooled sd).
  pooled <- sqrt((29 * 2.74^2 + 29 * 2.24^2) / 58)
  d5 <- 2 / pooled
  expect_equal(d5, 0.7991948, tolerance = 5e-7)
  m5 <- 30 + 30 - 2
  g5 <- d5 * exp(lgamma(m5 / 2) - 0.5 * log(m5 / 2) - lgamma((m5 - 1) / 2))
  expect_equal(g5, 0.7888081, tolerance = 5e-7)

  # Example 6: eta2, epsilon2, omega2 from F(4, 50) = 4.2317.
  f_stat <- 4.2317; df1 <- 4; df2 <- 50
  eta2 <- f_stat / (f_stat + df2 / df1)
  expect_equal(eta2, 0.2529151, tolerance = 5e-8)
  expect_equal((f_stat - 1) / (f_stat + df2 / df1), 0.1931483,
               tolerance = 5e-8)
  expect_equal((f_stat - 1) / (f_stat + (df2 + 1) / df1), 0.1903049,
               tolerance = 5e-8)
  fl <- function(lam) pf(f_stat, df1, df2, ncp = lam)
  lam_lo <- uniroot(function(lam) fl(lam) - 0.95, c(0, 100))$root
  lam_hi <- uniroot(function(lam) fl(lam) - 0.05, c(0, 1000))$root
  expect_equal(c(lam_lo, lam_hi) / (c(lam_lo, lam_hi) + df1 + df2 + 1),
               c(0.0521585, 0.3603621), tolerance = 5e-6)
})
