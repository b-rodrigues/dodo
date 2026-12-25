# Wave 24: [R] ci, [R] ztest / ztesti, and [R] prtesti verified against R closed-form oracles
# and unmodified lemykhuyen-statamaterials/files/code/statistical_inference_3.do.

test_that("ci means, proportions, and variances match R exact formulas", {
  tmp <- tempfile("dodo-ci-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  x <- c(12.1, 14.3, 11.8, 15.2, 13.7, 16.0, 12.9, 14.8, 13.1, 15.5)
  b <- c(1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1, 0, 1, 0)
  df <- data.frame(x = c(x, rep(NA_real_, 10)), b = b)
  dta_path <- file.path(tmp, "ci_in.dta")
  haven::write_dta(df, dta_path)

  do_path <- file.path(tmp, "run_ci.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "ci means x",
    'display "CM_N=" %12.0f r(N) " CM_M=" %12.8f r(mean) " CM_LB=" %12.8f r(lb) " CM_UB=" %12.8f r(ub)',
    "ci variances x",
    'display "CV_V=" %12.8f r(Var) " CV_LB=" %12.8f r(lb) " CV_UB=" %12.8f r(ub)',
    "ci proportions b, exact",
    'display "CP_EX_LB=" %12.8f r(lb) " CP_EX_UB=" %12.8f r(ub)',
    "ci proportions b, wald",
    'display "CP_WA_LB=" %12.8f r(lb) " CP_WA_UB=" %12.8f r(ub)',
    "ci proportions b, wilson",
    'display "CP_WI_LB=" %12.8f r(lb) " CP_WI_UB=" %12.8f r(ub)',
    "ci proportions b, agresti",
    'display "CP_AG_LB=" %12.8f r(lb) " CP_AG_UB=" %12.8f r(ub)',
    "ci proportions b, jeffreys",
    'display "CP_JE_LB=" %12.8f r(lb) " CP_JE_UB=" %12.8f r(ub)'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  # Means
  tt <- t.test(x)
  expect_equal(getn("CM_N"), 10)
  expect_equal(getn("CM_M"), mean(x), tolerance = 1e-6)
  expect_equal(getn("CM_LB"), tt$conf.int[1], tolerance = 1e-6)
  expect_equal(getn("CM_UB"), tt$conf.int[2], tolerance = 1e-6)

  # Variances
  v <- var(x)
  expect_equal(getn("CV_V"), v, tolerance = 1e-6)
  expect_equal(getn("CV_LB"), 9 * v / qchisq(0.975, 9), tolerance = 1e-6)
  expect_equal(getn("CV_UB"), 9 * v / qchisq(0.025, 9), tolerance = 1e-6)

  # Proportions (k = 12, n = 20)
  k <- sum(b); n <- length(b); p <- k / n; z <- qnorm(0.975)
  bt <- binom.test(k, n)
  expect_equal(getn("CP_EX_LB"), bt$conf.int[1], tolerance = 1e-6)
  expect_equal(getn("CP_EX_UB"), bt$conf.int[2], tolerance = 1e-6)
  se <- sqrt(p * (1 - p) / n)
  expect_equal(getn("CP_WA_LB"), p - z * se, tolerance = 1e-6)
  expect_equal(getn("CP_WA_UB"), p + z * se, tolerance = 1e-6)
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n) / denom
  expect_equal(getn("CP_WI_LB"), center - half, tolerance = 1e-6)
  expect_equal(getn("CP_WI_UB"), center + half, tolerance = 1e-6)
  nt <- n + z^2; pt <- (k + z^2 / 2) / nt; ha <- z * sqrt(pt * (1 - pt) / nt)
  expect_equal(getn("CP_AG_LB"), pt - ha, tolerance = 1e-6)
  expect_equal(getn("CP_AG_UB"), pt + ha, tolerance = 1e-6)
  expect_equal(getn("CP_JE_LB"), qbeta(0.025, k + 0.5, n - k + 0.5), tolerance = 1e-6)
  expect_equal(getn("CP_JE_UB"), qbeta(0.975, k + 0.5, n - k + 0.5), tolerance = 1e-6)
})

test_that("ztest, ztesti, prtesti, and statistical_inference_3.do match R", {
  script <- file.path(repo_root(), "corpus/projects/lemykhuyen-statamaterials/files/code/statistical_inference_3.do")
  skip_if_not(file.exists(script))
  tmp <- tempfile("dodo-zpr-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # Run the unmodified teaching script end-to-end (setting `global data` to bundled data/)
  wrap_path <- file.path(tmp, "run_inf3.do")
  writeLines(c(
    sprintf('global data "%s"', file.path(repo_root(), "corpus/projects/lemykhuyen-statamaterials/files/data")),
    sprintf('do "%s"', script)
  ), wrap_path)
  res_script <- run_dodo(wrap_path, workdir = tmp, quiet = FALSE)
  expect_equal(res_script$status, 0L)

  # Verify exact stored r() values against R closed-form formulas
  do_path <- file.path(tmp, "verify_zpr.do")
  writeLines(c(
    "ztesti 60 33000 7000 100 30250 7000, level(95)",
    'display "Z2_Z=" %12.8f r(z) " Z2_P=" %12.8f r(p)',
    "ztesti 25 18.5 3.2 17.0, level(95)",
    'display "Z1_Z=" %12.8f r(z) " Z1_P=" %12.8f r(p)',
    "prtesti 200 0.25 100 0.35, level(95)",
    'display "PR2_Z=" %12.8f r(z) " PR2_P=" %12.8f r(p)',
    "prtesti 120 75 0.5, count level(95)",
    'display "PR1_Z=" %12.8f r(z) " PR1_P=" %12.8f r(p)',
    "clear",
    "input double x",
    "10", "12", "14", "16", "18",
    "end",
    "ztest x == 12, sd(3)",
    'display "ZD_Z=" %12.8f r(z) " ZD_P=" %12.8f r(p)'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  z2 <- (33000 - 30250) / sqrt(7000^2 / 60 + 7000^2 / 100)
  expect_equal(getn("Z2_Z"), z2, tolerance = 1e-6)
  expect_equal(getn("Z2_P"), 2 * pnorm(-abs(z2)), tolerance = 1e-6)

  z1 <- (18.5 - 17.0) / (3.2 / sqrt(25))
  expect_equal(getn("Z1_Z"), z1, tolerance = 1e-6)
  expect_equal(getn("Z1_P"), 2 * pnorm(-abs(z1)), tolerance = 1e-6)

  pp <- (200 * 0.25 + 100 * 0.35) / 300
  pr2 <- (0.25 - 0.35) / sqrt(pp * (1 - pp) * (1 / 200 + 1 / 100))
  expect_equal(getn("PR2_Z"), pr2, tolerance = 1e-6)
  expect_equal(getn("PR2_P"), 2 * pnorm(-abs(pr2)), tolerance = 1e-6)

  pr1 <- (75 / 120 - 0.5) / sqrt(0.5 * 0.5 / 120)
  expect_equal(getn("PR1_Z"), pr1, tolerance = 1e-6)
  expect_equal(getn("PR1_P"), 2 * pnorm(-abs(pr1)), tolerance = 1e-6)

  zd <- (14 - 12) / (3 / sqrt(5))
  expect_equal(getn("ZD_Z"), zd, tolerance = 1e-6)
  expect_equal(getn("ZD_P"), 2 * pnorm(-abs(zd)), tolerance = 1e-6)
})
