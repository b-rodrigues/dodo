# Stata 19 Base Reference Manual — correlate
# https://www.stata.com/manuals/rcorrelate.pdf
#
# Examples 1-4 use census13.dta and auto1.dta:
#   correlate
#   correlate mrgrate dvcrate medage
#   correlate mrgrate dvcrate medage [w=pop]
#   correlate mrgrate dvcrate medage, covariance
#   pwcorr mpg price rep78 foreign, obs sig
#   pwcorr mpg price headroom rear_seat trunk rep78 foreign, print(.05) star(.01)
#   pwcorr mpg price headroom rear_seat trunk rep78 foreign, print(.05) bon

test_that("correlate: manual examples 1-4 correlation, covariance, and pwcorr", {
  res <- run_manual_example(
    c(
      'use "census13.dta", clear',
      "correlate",
      "correlate mrgrate dvcrate medage",
      "correlate mrgrate dvcrate medage [w=pop]",
      "correlate mrgrate dvcrate medage, covariance",
      'use "auto1.dta", clear',
      "pwcorr mpg price rep78 foreign, obs sig",
      "pwcorr mpg price headroom rear_seat trunk rep78 foreign, print(.05) star(.01)",
      "pwcorr mpg price headroom rear_seat trunk rep78 foreign, print(.05) bon"
    ),
    data = c("census13", "auto1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: unweighted correlations.
  expect_manual_output_match(res, "\\(obs=50\\)")
  expect_manual_output_match(res, "mrgrate\\s+1\\.0000")
  expect_manual_output_match(res, "dvcrate\\s+0\\.7700\\s+1\\.0000")
  expect_manual_output_match(res, "medage\\s+-0\\.0177\\s+-0\\.2229\\s+1\\.0000")
  expect_manual_output_match(res, "medagesq\\s+-0\\.2192\\s+1\\.0000")

  # Example 2: analytic weights.
  expect_manual_output_match(res, "\\(analytic weights assumed\\)")
  expect_manual_output_match(res, "\\(sum of wgt is 225,907,472\\)")
  expect_manual_output_match(res, "dvcrate\\s+0\\.5854\\s+1\\.0000")
  expect_manual_output_match(res, "medage\\s+-0\\.1316\\s+-0\\.2833\\s+1\\.0000")

  # Example 3: covariance matrix.
  expect_manual_output_match(res, "mrgrate\\s+\\.000662")
  expect_manual_output_match(res, "dvcrate\\s+\\.000063\\s+1\\.0e-05")
  expect_manual_output_match(res, "medage\\s+-?\\.?000769\\s+-?\\.?001191\\s+2\\.86775")

  # Example 4: pairwise correlations with observations and significance.
  expect_manual_output_match(res, "price\\s+-0\\.4594\\s+1\\.0000")
  expect_manual_output_match(res, "rep78\\s+0\\.3739\\s+0\\.0066\\s+1\\.0000")
  expect_manual_output_match(res, "foreign\\s+0\\.3613\\s+0\\.0487\\s+0\\.5922\\s+1\\.0000")
  expect_manual_output_match(res, "0\\.0016\\s+0\\.9574")
  expect_manual_output_match(res, "69\\s+69\\s+69")

  # print(.05) star(.01).
  expect_manual_output_match(res, "price\\s+-0\\.4594\\*\\s+1\\.0000")
  expect_manual_output_match(res, "rep78\\s+0\\.3739\\*")
  expect_manual_output_match(res, "foreign\\s+0\\.3613\\*\\s+-0\\.2939\\s+-0\\.2409\\s+-0\\.3594\\*\\s+0\\.5922\\*\\s+1\\.0000")
  expect_manual_output_match(res, "headroom\\s+-0\\.4220\\*\\s+1\\.0000")
  expect_manual_output_match(res, "rear_seat\\s+-0\\.5213\\*\\s+0\\.4194\\*\\s+0\\.5238\\*\\s+1\\.0000")

  # Bonferroni print(.05): coefficients below the adjusted threshold are blank.
  expect_manual_output_match(res, "foreign\\s+0\\.3613\\s+-0\\.3594\\s+0\\.5922\\s+1\\.0000")
})

test_that("correlate: R oracle reproduces weighted/unweighted correlations and pwcorr", {
  d <- haven::read_dta(manual_data_path("census13"))
  vars <- c("mrgrate", "dvcrate", "medage")
  X <- as.matrix(as.data.frame(d[, vars]))
  cmat <- cor(X)
  expect_equal(unname(cmat["dvcrate", "mrgrate"]), 0.769964, tolerance = 5e-5)
  expect_equal(unname(cmat["medage", "mrgrate"]), -0.017654, tolerance = 5e-5)
  expect_equal(unname(cmat["medage", "dvcrate"]), -0.222932, tolerance = 5e-5)

  w <- as.numeric(d$pop)
  expect_equal(sum(w), 225907472)
  wm <- colSums(X * w) / sum(w)
  Xc <- sweep(X, 2, wm)
  Cw <- crossprod(sqrt(w) * Xc) / sum(w)
  Rc <- cov2cor(Cw)
  expect_equal(unname(Rc["dvcrate", "mrgrate"]), 0.5854, tolerance = 5e-5)
  expect_equal(unname(Rc["medage", "mrgrate"]), -0.1316, tolerance = 5e-5)
  expect_equal(unname(Rc["medage", "dvcrate"]), -0.2833, tolerance = 5e-5)

  covm <- cov(X)
  expect_equal(unname(covm["mrgrate", "mrgrate"]), 0.000662, tolerance = 5e-7)
  expect_equal(unname(covm["dvcrate", "mrgrate"]), 0.000063, tolerance = 5e-7)
  expect_equal(unname(covm["dvcrate", "dvcrate"]), 1.0e-05, tolerance = 5e-7)
  expect_equal(unname(covm["medage", "mrgrate"]), -0.000769, tolerance = 5e-7)
  expect_equal(unname(covm["medage", "dvcrate"]), -0.001191, tolerance = 5e-7)
  expect_equal(unname(covm["medage", "medage"]), 2.867755, tolerance = 5e-5)

  a <- haven::read_dta(manual_data_path("auto1"))
  pair <- function(x, y) {
    ok <- complete.cases(a[[x]], a[[y]])
    n <- sum(ok)
    r <- cor(as.numeric(a[[x]][ok]), as.numeric(a[[y]][ok]))
    p <- 2 * pt(abs(r) * sqrt(n - 2) / sqrt(1 - r^2), n - 2, lower.tail = FALSE)
    c(n = n, r = r, p = p)
  }
  expect_equal(unname(pair("mpg", "price")), c(74, -0.4594, 0.0000),
               tolerance = 5e-4)
  expect_equal(unname(pair("mpg", "rep78")), c(69, 0.3739, 0.0016),
               tolerance = 5e-4)
  expect_equal(unname(pair("price", "rep78")), c(69, 0.0066, 0.9574),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "mpg")), c(74, 0.3613, 0.0016),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "price")), c(74, 0.0487, 0.6802),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "rep78")), c(69, 0.5922, 0.0000),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "headroom")), c(74, -0.2939, 0.0110),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "rear_seat")), c(74, -0.2409, 0.0387),
               tolerance = 5e-4)
  expect_equal(unname(pair("foreign", "trunk")), c(74, -0.3594, 0.0017),
               tolerance = 5e-4)

  # Bonferroni-adjusted p-values blank the same cells as the manual output.
  k <- 21
  expect_gt(min(1, k * pair("foreign", "headroom")[["p"]]), 0.05)
  expect_lt(min(1, k * pair("foreign", "trunk")[["p"]]), 0.05)
})
