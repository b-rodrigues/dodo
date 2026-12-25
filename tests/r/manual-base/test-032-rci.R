# Stata 19 Base Reference Manual — ci
# https://www.stata.com/manuals/rci.pdf
#
# Examples 1–16 cover normal means, by-groups, formats, Poisson means/exposure,
# binomial proportions (exact, Wilson, Agresti–Coull, Jeffreys), variances and
# standard deviations (normal and Bonett), and the immediate cii forms.

test_that("ci: manual examples 1-10 data-driven output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ci means mpg price",
      "ci means mpg price, level(99)",
      "by foreign: ci means mpg, total",
      "format mpg %9.2f",
      "ci means mpg",
      'use "petri.dta", clear',
      "ci means count, poisson",
      "ci means count, exposure(area)",
      'use "petrinone.dta", clear',
      "ci means count, poisson",
      'use "promo.dta", clear',
      "ci proportions promoted",
      "ci proportions promoted, wilson",
      "ci proportions promoted, agresti",
      "ci proportions promoted, jeffreys",
      'use "promonone.dta", clear',
      "ci proportions promoted",
      'use "auto.dta", clear',
      "ci proportions mpg foreign",
      'use "peas_normdist.dta", clear',
      "ci variances weight",
      "ci variances weight, sd",
      "ci variances weight, sd bonett",
      'use "peas_tdist.dta", clear',
      "ci variances weight, sd",
      "ci variances weight, sd bonett"
    ),
    data = c("petri", "petrinone", "promo", "promonone",
             "peas_normdist", "peas_tdist")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Examples 1–3.
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+19\\.9569\\s+22\\.63769")
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+342\\.8719\\s+5481\\.914\\s+6848\\.6")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+19\\.51849\\s+23\\.07611")
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+342\\.8719\\s+5258\\.405\\s+7072\\.108")
  expect_manual_output_match(res, "foreign = Domestic")
  expect_manual_output_match(res, "mpg\\s+52\\s+19\\.82692\\s+\\.657777\\s+18\\.50638\\s+21\\.14747")
  expect_manual_output_match(res, "foreign = Foreign")
  expect_manual_output_match(res, "mpg\\s+22\\s+24\\.77273\\s+1\\.40951\\s+21\\.84149\\s+27\\.70396")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.30\\s+0\\.67\\s+19\\.96\\s+22\\.64")

  # Examples 4–5: Poisson and exposure.
  expect_manual_output_match(res, "Poisson exact")
  expect_manual_output_match(res, "count\\s+36\\s+2\\.333333\\s+\\.2545875\\s+1\\.861158\\s+2\\.888825")
  expect_manual_output_match(res, "count\\s+3\\s+28\\s+3\\.055051\\s+22\\.3339\\s+34\\.66591")
  expect_manual_output_match(res, "count\\s+36\\s+0\\s+0\\s+0\\s+\\.1024689\\*")
  expect_manual_output_match(res, "one-sided, 97\\.5% confidence interval")

  # Examples 6–7: proportions.
  expect_manual_output_match(res, "Binomial exact")
  expect_manual_output_match(res, "promoted\\s+20\\s+\\.1\\s+\\.067082\\s+\\.0123485\\s+\\.3169827")
  expect_manual_output_match(res, "Wilson")
  expect_manual_output_match(res, "promoted\\s+20\\s+\\.1\\s+\\.067082\\s+\\.0278665\\s+\\.3010336")
  expect_manual_output_match(res, "Agresti- ?Coull")
  expect_manual_output_match(res, "promoted\\s+20\\s+\\.1\\s+\\.067082\\s+\\.0156562\\s+\\.3132439")
  expect_manual_output_match(res, "Jeffreys")
  expect_manual_output_match(res, "promoted\\s+20\\s+\\.1\\s+\\.067082\\s+\\.0213725\\s+\\.2838533")
  expect_manual_output_match(res, "promoted\\s+20\\s+0\\s+0\\s+0\\s+\\.1684335\\*")
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.0531331\\s+\\.196584\\s+\\.4148353")
  expect_manual_output_match(res, "Note: The results are produced only for binary \\(0/1\\) variables\\.")

  # Examples 8–10: variance and sd, including Bonett.
  expect_manual_output_match(res, "weight\\s+8\\s+\\.3888409\\s+\\.1699823\\s+1\\.610708")
  expect_manual_output_match(res, "weight\\s+8\\s+\\.6235711\\s+\\.4122891\\s+1\\.269137")
  expect_manual_output_match(res, "Bonett")
  expect_manual_output_match(res, "weight\\s+8\\s+\\.6235711\\s+\\.3997041\\s+1\\.288498")
  expect_manual_output_match(res, "weight\\s+8\\s+2\\.226558\\s+1\\.472143\\s+4\\.531652")
  expect_manual_output_match(res, "weight\\s+8\\s+2\\.226558\\s+1\\.137505\\s+5\\.772519")
})

test_that("ci: manual examples 11-16 immediate cii output", {
  res <- run_do_string(
    c(
      "cii means 166 19509 4379",
      "cii means 256 22557 5003",
      "cii means 1 27, poisson",
      "cii proportions 10 1, level(99)",
      "cii variances 15 0.5",
      "cii variances 10 0.56, sd",
      "cii variances 10 0.56 5, sd bonett"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "166\\s+19509\\s+339\\.8763\\s+18837\\.93\\s+20180\\.07")
  expect_manual_output_match(res, "256\\s+22557\\s+312\\.6875\\s+21941\\.22\\s+23172\\.78")
  expect_manual_output_match(res, "Poisson exact")
  expect_manual_output_match(res, "1\\s+27\\s+5\\.196152\\s+17\\.79317\\s+39\\.28358")
  expect_manual_output_match(res, "10\\s+\\.1\\s+\\.0948683\\s+\\.0005011\\s+\\.5442871")
  expect_manual_output_match(res, "15\\s+\\.5\\s+\\.2680047\\s+1\\.243621")
  expect_manual_output_match(res, "10\\s+\\.56\\s+\\.3851877\\s+1\\.022342")
  expect_manual_output_match(res, "Bonett")
  expect_manual_output_match(res, "10\\s+\\.56\\s+\\.2689449\\s+1\\.45029")
})

test_that("ci: R oracle reproduces the manual confidence interval formulas", {
  alpha <- 0.05
  z <- qnorm(1 - alpha / 2)
  normal_mean <- function(x, level = 0.95) {
    n <- length(x)
    xb <- mean(x)
    se <- sd(x) / sqrt(n)
    tq <- qt(1 - (1 - level) / 2, n - 1)
    c(mean = xb, se = se, lb = xb - tq * se, ub = xb + tq * se)
  }
  poisson_exact <- function(k, exposure, level = 0.95) {
    a <- 1 - level
    lo <- if (k == 0) 0 else qgamma(a / 2, shape = k) / exposure
    hi <- qgamma(1 - a / 2, shape = k + 1) / exposure
    c(mean = k / exposure, se = sqrt(k) / exposure, lb = lo, ub = hi)
  }
  binom_ci <- function(k, n, method = "exact", level = 0.95) {
    a <- 1 - level
    zq <- qnorm(1 - a / 2)
    p <- k / n
    se <- sqrt(p * (1 - p) / n)
    if (method == "exact") {
      lb <- if (k == 0) 0 else qbeta(a / 2, k, n - k + 1)
      ub <- if (k == n) 1 else qbeta(1 - a / 2, k + 1, n - k)
    } else if (method == "wilson") {
      den <- n + zq^2
      center <- (k + zq^2 / 2) / den
      half <- zq * sqrt(n) / den * sqrt(p * (1 - p) + zq^2 / (4 * n))
      lb <- center - half
      ub <- center + half
    } else if (method == "agresti") {
      pt <- (k + zq^2 / 2) / (n + zq^2)
      nt <- n + zq^2
      half <- zq * sqrt(pt * (1 - pt) / nt)
      lb <- pt - half
      ub <- pt + half
    } else if (method == "jeffreys") {
      lb <- qbeta(a / 2, k + 0.5, n - k + 0.5)
      ub <- qbeta(1 - a / 2, k + 0.5, n - k + 0.5)
    } else if (method == "wald") {
      lb <- p - zq * se
      ub <- p + zq * se
    }
    c(prop = p, se = se, lb = lb, ub = ub)
  }
  var_ci <- function(x, level = 0.95, sd_out = FALSE) {
    n <- length(x)
    v <- var(x)
    a <- 1 - level
    lbv <- (n - 1) * v / qchisq(1 - a / 2, n - 1)
    ubv <- (n - 1) * v / qchisq(a / 2, n - 1)
    if (sd_out) c(est = sqrt(v), lb = sqrt(lbv), ub = sqrt(ubv))
    else c(est = v, lb = lbv, ub = ubv)
  }
  bonett_ci <- function(x, level = 0.95, kurtosis = NULL) {
    n <- length(x)
    zq <- qnorm(1 - (1 - level) / 2)
    c_fac <- n / (n - zq)
    if (is.null(kurtosis)) {
      trim_prop <- 1 / (2 * sqrt(n - 4))
      m <- mean(x, trim = trim_prop)
      g4 <- n * sum((x - m)^4) / sum((x - mean(x))^2)^2
    } else {
      g4 <- kurtosis
    }
    se <- c_fac * sqrt((g4 - (n - 3) / n) / (n - 1))
    center <- log(c_fac * var(x))
    c(est = sqrt(var(x)),
      lb = sqrt(exp(center - zq * se)),
      ub = sqrt(exp(center + zq * se)))
  }

  auto <- manual_auto_df()
  expect_equal(unname(normal_mean(auto$mpg)[c("mean", "se", "lb", "ub")]),
               c(21.2973, 0.6725511, 19.9569, 22.63769), tolerance = 5e-4)
  expect_equal(unname(normal_mean(auto$price)[c("lb", "ub")]),
               c(5481.914, 6848.6), tolerance = 5e-3)
  expect_equal(unname(normal_mean(auto$mpg, 0.99)[c("lb", "ub")]),
               c(19.51849, 23.07611), tolerance = 5e-3)
  dom <- auto$mpg[as.integer(auto$foreign) == 0]
  for_mpg <- auto$mpg[as.integer(auto$foreign) == 1]
  expect_equal(unname(normal_mean(dom)[c("mean", "se", "lb", "ub")]),
               c(19.82692, 0.657777, 18.50638, 21.14747), tolerance = 5e-4)
  expect_equal(unname(normal_mean(for_mpg)[c("mean", "se", "lb", "ub")]),
               c(24.77273, 1.40951, 21.84149, 27.70396), tolerance = 5e-4)

  petri <- haven::read_dta(manual_data_path("petri"))
  k_count <- sum(petri$count)
  expect_equal(poisson_exact(k_count, nrow(petri)),
               c(mean = 2.333333, se = 0.2545875, lb = 1.861158, ub = 2.888825),
               tolerance = 5e-4)
  expect_equal(poisson_exact(k_count, sum(petri$area)),
               c(mean = 28, se = 3.055051, lb = 22.3339, ub = 34.66591),
               tolerance = 5e-4)
  petrinone <- haven::read_dta(manual_data_path("petrinone"))
  expect_equal(poisson_exact(sum(petrinone$count), nrow(petrinone)),
               c(mean = 0, se = 0, lb = 0, ub = 0.1024689), tolerance = 5e-5)

  promo <- haven::read_dta(manual_data_path("promo"))
  k <- sum(promo$promoted)
  n <- nrow(promo)
  for (m in c("exact", "wilson", "agresti", "jeffreys")) {
    got <- binom_ci(k, n, m)
    expected <- switch(
      m,
      exact = c(.1, .067082, .0123485, .3169827),
      wilson = c(.1, .067082, .0278665, .3010336),
      agresti = c(.1, .067082, .0156562, .3132439),
      jeffreys = c(.1, .067082, .0213725, .2838533)
    )
    expect_equal(unname(got), expected, tolerance = 5e-5)
  }
  promonone <- haven::read_dta(manual_data_path("promonone"))
  expect_equal(unname(binom_ci(0, nrow(promonone), "exact")),
               c(0, 0, 0, 0.1684335), tolerance = 5e-5)
  foreign <- as.integer(auto$foreign)
  expect_equal(unname(binom_ci(sum(foreign), length(foreign), "exact")),
               c(0.2972973, 0.0531331, 0.196584, 0.4148353), tolerance = 5e-5)

  peas_n <- haven::read_dta(manual_data_path("peas_normdist"))$weight
  expect_equal(unname(var_ci(peas_n)), c(0.3888409, 0.1699823, 1.610708),
               tolerance = 5e-5)
  expect_equal(unname(var_ci(peas_n, sd_out = TRUE)),
               c(0.6235711, 0.4122891, 1.269137), tolerance = 5e-5)
  expect_equal(unname(bonett_ci(peas_n)),
               c(0.6235711, 0.3997041, 1.288498), tolerance = 5e-5)
  peas_t <- haven::read_dta(manual_data_path("peas_tdist"))$weight
  expect_equal(unname(var_ci(peas_t, sd_out = TRUE)),
               c(2.226558, 1.472143, 4.531652), tolerance = 5e-5)
  expect_equal(unname(bonett_ci(peas_t)),
               c(2.226558, 1.137505, 5.772519), tolerance = 5e-5)

  expect_equal(unname(normal_mean(rep(19509, 166))["mean"]), 19509)
  expect_equal(c(19509 - qt(.975, 165) * 4379 / sqrt(166),
                 19509 + qt(.975, 165) * 4379 / sqrt(166)),
               c(18837.93, 20180.07), tolerance = 5e-3)
  expect_equal(c(22557 - qt(.975, 255) * 5003 / sqrt(256),
                 22557 + qt(.975, 255) * 5003 / sqrt(256)),
               c(21941.22, 23172.78), tolerance = 5e-3)
  expect_equal(poisson_exact(27, 1),
               c(mean = 27, se = 5.196152, lb = 17.79317, ub = 39.28358),
               tolerance = 5e-4)
  expect_equal(unname(binom_ci(1, 10, "exact", 0.99)),
               c(.1, .0948683, .0005011, .5442871), tolerance = 5e-5)
  expect_equal(unname(var_ci(rep(0, 15), level = 0.95)["est"]), 0)

  n15 <- 15; v15 <- 0.5; a <- .05
  expect_equal(c(v15, (n15 - 1) * v15 / qchisq(1 - a / 2, n15 - 1),
                 (n15 - 1) * v15 / qchisq(a / 2, n15 - 1)),
               c(.5, .2680047, 1.243621), tolerance = 5e-5)
  n10 <- 10; sd10 <- 0.56; v10 <- sd10^2
  expect_equal(c(sd10, sqrt((n10 - 1) * v10 / qchisq(1 - a / 2, n10 - 1)),
                 sqrt((n10 - 1) * v10 / qchisq(a / 2, n10 - 1))),
               c(.56, .3851877, 1.022342), tolerance = 5e-5)
  # Immediate Bonett for n=10 with supplied kurtosis 5.
  zq <- qnorm(.975); cf <- n10 / (n10 - zq)
  se <- cf * sqrt((5 - (n10 - 3) / n10) / (n10 - 1))
  expect_equal(c(sd10, sqrt(exp(log(cf * v10) - zq * se)),
                 sqrt(exp(log(cf * v10) + zq * se))),
               c(.56, .2689449, 1.45029), tolerance = 5e-5)
})
