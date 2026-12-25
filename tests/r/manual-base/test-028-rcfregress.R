# Stata 19 Base Reference Manual — cfregress
# https://www.stata.com/manuals/rcfregress.pdf
#
# Example 1 uses the 1980 census housing dataset hsng (50 states):
#   replace hsngval = hsngval/1000
#   replace faminc = faminc/1000
#   cfregress rent pcturban (hsngval = faminc i.region)
#   cfregress rent pcturban (hsngval = faminc i.region, interact(faminc))
#   estat endogenous
# Example 2 uses hsng with an endogenous interaction term.
# Example 3 uses drugexp (6,000 observations) with a probit first stage.

test_that("cfregress: manual examples 1-3 output and endogeneity tests", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "replace hsngval = hsngval/1000",
      "replace faminc = faminc/1000",
      "cfregress rent pcturban (hsngval = faminc i.region)",
      "cfregress rent pcturban (hsngval = faminc i.region, interact(faminc))",
      "estat endogenous",
      "cfregress rent pcturban faminc (hsngval = i.region, interact(faminc)), mainonly(c.hsngval#c.faminc)",
      'use "drugexp.dta", clear',
      "cfregress lndrug age lninc (ins = i.married i.work, probit interact(i.ins)), mainonly(i.chron) vce(robust)",
      "cfregress lndrug age lninc (ins = i.married i.work, probit), mainonly(i.chron) vce(robust)"
    ),
    data = c("hsng", "drugexp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: linear control function.
  expect_manual_output_match(res, "Number of obs =\\s+50")
  expect_manual_output_match(res, "Wald chi2\\(2\\) =\\s+90\\.76")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared =\\s+0\\.5989")
  expect_manual_output_match(res, "Root MSE =\\s+22\\.1656")
  expect_manual_output_match(res, "hsngval\\s+2\\.239833\\s+\\.3284392\\s+6\\.82\\s+0\\.000\\s+1\\.596104\\s+2\\.883562")
  expect_manual_output_match(res, "pcturban\\s+\\.081516\\s+\\.2987652\\s+0\\.27\\s+0\\.785\\s+-?\\.?504053\\s+\\.667085")
  expect_manual_output_match(res, "_cons\\s+120\\.7065\\s+15\\.22839\\s+7\\.93\\s+0\\.000\\s+90\\.85942\\s+150\\.5536")
  expect_manual_output_match(res, "cf\\(hsngval\\)\\s+-1\\.588908\\s+\\.4333422\\s+-3\\.67\\s+0\\.000\\s+-2\\.438243\\s+-?\\.?7395726")
  expect_manual_output_match(res, "Instruments for hsngval: faminc 2\\.region 3\\.region 4\\.region")

  # Example 1 with cf interaction.
  expect_manual_output_match(res, "Wald chi2\\(2\\) =\\s+95\\.16")
  expect_manual_output_match(res, "R-squared =\\s+0\\.5945")
  expect_manual_output_match(res, "Root MSE =\\s+22\\.2851")
  expect_manual_output_match(res, "hsngval\\s+2\\.155381\\s+\\.3437284\\s+6\\.27\\s+0\\.000\\s+1\\.481686\\s+2\\.829076")
  expect_manual_output_match(res, "pcturban\\s+\\.4794597\\s+\\.2362242\\s+2\\.03\\s+0\\.042\\s+\\.0164688\\s+\\.9424506")
  expect_manual_output_match(res, "cf\\(hsngval\\)\\s+10\\.66765\\s+3\\.619442\\s+2\\.95\\s+0\\.003\\s+3\\.573673\\s+17\\.76163")
  expect_manual_output_match(res, "faminc\\s+-?\\.?5610651\\s+\\.1743049\\s+-3\\.22\\s+0\\.001\\s+-?\\.?9026965\\s+-?\\.?2194338")
  expect_manual_output_match(res, "chi2\\( 2\\) =\\s+15\\.30")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0005")

  # Example 2: endogenous interaction in the main equation and mainonly.
  expect_manual_output_match(res, "Wald chi2\\(4\\) =\\s+169\\.37")
  expect_manual_output_match(res, "R-squared =\\s+0\\.7694")
  expect_manual_output_match(res, "Root MSE =\\s+16\\.8055")
  expect_manual_output_match(res, "hsngval\\s+-?\\.?1299135\\s+1\\.66665\\s+-0\\.08\\s+0\\.938\\s+-3\\.396487\\s+3\\.13666")
  expect_manual_output_match(res, "c\\.faminc\\s+\\.0744869\\s+\\.078061\\s+0\\.95\\s+0\\.340")
  expect_manual_output_match(res, "cf\\(hsngval\\)\\s+7\\.225214\\s+2\\.793552\\s+2\\.59\\s+0\\.010\\s+1\\.749952\\s+12\\.70048")
  expect_manual_output_match(res, "faminc\\s+-?\\.?374434\\s+\\.1321422\\s+-2\\.83\\s+0\\.005\\s+-?\\.?633428\\s+-?\\.?1154401")

  # Example 3: probit first stage, with and without cf interaction.
  expect_manual_output_match(res, "Number of obs =\\s+6,000")
  expect_manual_output_match(res, "Wald chi2\\(4\\) =\\s+1973\\.78")
  expect_manual_output_match(res, "R-squared =\\s+0\\.2432")
  expect_manual_output_match(res, "Root MSE =\\s+1\\.2172")
  expect_manual_output_match(res, "1\\.ins\\s+-?\\.?8598836\\s+\\.3483648\\s+-2\\.47\\s+0\\.014\\s+-1\\.542666\\s+-?\\.?1771011")
  expect_manual_output_match(res, "1\\.chron\\s+\\.4671725\\s+\\.0319731\\s+14\\.61\\s+0\\.000\\s+\\.4045064\\s+\\.5298387")
  expect_manual_output_match(res, "age\\s+\\.1021359\\s+\\.00292\\s+34\\.98\\s+0\\.000\\s+\\.0964128\\s+\\.1078589")
  expect_manual_output_match(res, "lninc\\s+\\.0550672\\s+\\.0225036\\s+2\\.45\\s+0\\.014\\s+\\.0109609\\s+\\.0991735")
  expect_manual_output_match(res, "cf\\(1\\.ins\\)\\s+\\.5252243\\s+\\.226367\\s+2\\.32\\s+0\\.020\\s+\\.0815532\\s+\\.9688954")
  expect_manual_output_match(res, "1\\s+\\.2702095\\s+\\.2585099\\s+1\\.05\\s+0\\.296\\s+-?\\.?2364605\\s+\\.7768796")
  expect_manual_output_match(res, "Wald chi2\\(4\\) =\\s+2833\\.77")
  expect_manual_output_match(res, "R-squared =\\s+0\\.2393")
  expect_manual_output_match(res, "Root MSE =\\s+1\\.2203")
  expect_manual_output_match(res, "1\\.ins\\s+-?\\.?8992025\\s+\\.3399829\\s+-2\\.64\\s+0\\.008\\s+-1\\.565557\\s+-?\\.?2328483")
  expect_manual_output_match(res, "cf\\(1\\.ins\\)\\s+\\.6157838\\s+\\.1991464\\s+3\\.09\\s+0\\.002\\s+\\.225464\\s+1\\.006104")
})

test_that("cfregress: R oracle reproduces manual examples 1-3 control-function regressions", {
  d <- haven::read_dta(manual_data_path("hsng"))
  d$hsngval <- d$hsngval / 1000
  d$faminc <- d$faminc / 1000
  d$region <- factor(as.integer(d$region))

  struct_stats <- function(fit, main_terms) {
    X <- model.matrix(fit)
    b <- coef(fit)
    yh <- as.numeric(X[, main_terms, drop = FALSE] %*% b[main_terms])
    y <- fit$model[[1]]
    sse <- sum((y - yh)^2)
    sst <- sum((y - mean(y))^2)
    c(r2 = 1 - sse / sst, rmse = sqrt(sse / length(y)))
  }

  # Example 1.
  fs1 <- lm(hsngval ~ pcturban + faminc + region, data = d)
  v1 <- resid(fs1)
  f1 <- lm(rent ~ pcturban + hsngval + v1, data = d)
  expect_equal(unname(coef(f1)[c("(Intercept)", "pcturban", "hsngval", "v1")]),
               c(120.7065, 0.081516, 2.239833, -1.588908), tolerance = 5e-4)
  expect_equal(struct_stats(f1, c("(Intercept)", "pcturban", "hsngval")),
               c(r2 = 0.5989, rmse = 22.1656), tolerance = 5e-4)

  # Example 1 with cf(hsngval)#faminc.
  f1i <- lm(rent ~ pcturban + hsngval + v1 + I(v1 * faminc), data = d)
  expect_equal(coef(f1i)[["hsngval"]], 2.155381, tolerance = 1e-3)
  expect_equal(coef(f1i)[["pcturban"]], 0.4794597, tolerance = 1e-3)
  expect_equal(coef(f1i)[["v1"]], 10.66765, tolerance = 2e-3)
  expect_equal(coef(f1i)[["I(v1 * faminc)"]], -0.5610651, tolerance = 5e-4)
  expect_equal(struct_stats(f1i, c("(Intercept)", "pcturban", "hsngval")),
               c(r2 = 0.5945, rmse = 22.2851), tolerance = 5e-4)

  # Example 2: endogenous interaction in main equation.
  fs2 <- lm(hsngval ~ pcturban + faminc + region, data = d)
  v2 <- resid(fs2)
  f2 <- lm(rent ~ pcturban + faminc + hsngval + I(hsngval * faminc) +
             v2 + I(v2 * faminc), data = d)
  expect_equal(unname(coef(f2)[c("(Intercept)", "pcturban", "faminc", "hsngval",
                                 "I(hsngval * faminc)", "v2", "I(v2 * faminc)")]),
               c(125.9643, 0.405831, 0.7928874, -0.1299135, 0.0744869,
                 7.225214, -0.374434), tolerance = 5e-3)
  expect_equal(
    struct_stats(f2, c("(Intercept)", "pcturban", "faminc", "hsngval",
                       "I(hsngval * faminc)")),
    c(r2 = 0.7694, rmse = 16.8055), tolerance = 5e-4
  )

  # Example 3: probit first stage for ins.
  e <- haven::read_dta(manual_data_path("drugexp"))
  fit_probit <- function(X, y) {
    obj <- function(b) {
      eta <- as.numeric(X %*% b)
      -sum(y * pnorm(eta, log.p = TRUE) +
             (1 - y) * pnorm(eta, lower.tail = FALSE, log.p = TRUE))
    }
    optim(rep(0, ncol(X)), obj, method = "BFGS",
          control = list(reltol = 1e-12, maxit = 1000))
  }
  pf <- fit_probit(
    cbind(1, age = e$age, lninc = e$lninc, married = e$married, work = e$work),
    as.numeric(e$ins)
  )
  eta <- as.numeric(cbind(1, e$age, e$lninc, e$married, e$work) %*% pf$par)
  cf <- as.numeric(e$ins) * dnorm(eta) / pnorm(eta) -
    (1 - as.numeric(e$ins)) * dnorm(-eta) / pnorm(-eta)

  f3 <- lm(lndrug ~ ins + chron + age + lninc + cf + I(cf * ins), data = e)
  expect_equal(unname(coef(f3)[c("(Intercept)", "ins", "chron", "age", "lninc", "cf", "I(cf * ins)")]),
               c(1.665539, -0.8598836, 0.4671725, 0.1021359, 0.0550672,
                 0.5252243, 0.2702095), tolerance = 5e-3)
  expect_equal(
    struct_stats(f3, c("(Intercept)", "ins", "chron", "age", "lninc")),
    c(r2 = 0.2432, rmse = 1.2172), tolerance = 2e-4
  )

  f3b <- lm(lndrug ~ ins + chron + age + lninc + cf, data = e)
  expect_equal(unname(coef(f3b)[c("(Intercept)", "ins", "chron", "age", "lninc", "cf")]),
               c(1.827957, -0.8992025, 0.4675479, 0.1011597, 0.0505756,
                 0.6157838), tolerance = 5e-3)
  expect_equal(
    struct_stats(f3b, c("(Intercept)", "ins", "chron", "age", "lninc")),
    c(r2 = 0.2393, rmse = 1.2203), tolerance = 2e-4
  )
})
