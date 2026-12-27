# Stata 19 Base Reference Manual — cloglog
# https://www.stata.com/manuals/rcloglog.pdf
#
# Example 1 fits complementary log–log models of foreign car ownership on
# weight and mpg using auto.dta, including vce(robust).
# Example 2 fits union on age grade not_smsa south##c.year using union.dta,
# first with conventional standard errors, then with clustered standard errors
# (`vce(cluster id)` abbreviates `idcode`), and finally compares against
# `xtcloglog ..., pa nolog`.

test_that("cloglog: manual examples 1-2 coefficients, standard errors, and fit", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "cloglog foreign weight mpg",
      "cloglog foreign weight mpg, vce(robust)",
      'use "union.dta", clear',
      "cloglog union age grade not_smsa south##c.year",
      "cloglog union age grade not_smsa south##c.year, vce(cluster id) nolog"
    ),
    data = "union"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "foreign is labeled and all values are documented in the label\\.")

  # Example 1: auto.
  expect_manual_output_match(res, "Complementary log- ?log regression\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Zero outcomes\\s*=\\s*52")
  expect_manual_output_match(res, "Nonzero outcomes\\s*=\\s*22")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*34\\.58")
  expect_manual_output_match(res, "Log likelihood =\\s*-27\\.742769")
  expect_manual_output_match(res, "weight\\s+-?\\.?0029153\\s+\\.0006974\\s+-4\\.18\\s+0\\.000\\s+-?\\.?0042823\\s+-?\\.?0015483")
  expect_manual_output_match(res, "mpg\\s+-?\\.?1422911\\s+\\.076387\\s+-1\\.86\\s+0\\.062\\s+-?\\.?2920069\\s+\\.0074247")
  expect_manual_output_match(res, "_cons\\s+10\\.09694\\s+3\\.351841\\s+3\\.01\\s+0\\.003\\s+3\\.527448\\s+16\\.66642")

  # Example 1: robust.
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s*=\\s*29\\.74")
  expect_manual_output_match(res, "Log pseudolikelihood =\\s*-27\\.742769")
  expect_manual_output_match(res, "weight\\s+-?\\.?0029153\\s+\\.0007484\\s+-3\\.90\\s+0\\.000\\s+-?\\.?0043822\\s+-?\\.?0014484")
  expect_manual_output_match(res, "mpg\\s+-?\\.?1422911\\s+\\.1102466\\s+-1\\.29\\s+0\\.197\\s+-?\\.?3583704\\s+\\.0737882")
  expect_manual_output_match(res, "_cons\\s+10\\.09694\\s+4\\.317305\\s+2\\.34\\s+0\\.019\\s+1\\.635174\\s+18\\.5587")

  # Example 2: union, conventional.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(res, "Zero outcomes\\s*=\\s*20,389")
  expect_manual_output_match(res, "Nonzero outcomes\\s*=\\s*5,811")
  expect_manual_output_match(res, "LR chi2\\(6\\)\\s*=\\s*647\\.24")
  expect_manual_output_match(res, "Log likelihood =\\s*-13540\\.607")
  expect_manual_output_match(res, "age\\s+\\.0185346\\s+\\.0043616\\s+4\\.25\\s+0\\.000\\s+\\.009986\\s+\\.0270833")
  expect_manual_output_match(res, "grade\\s+\\.0452772\\s+\\.0057125\\s+7\\.93\\s+0\\.000\\s+\\.0340809\\s+\\.0564736")
  expect_manual_output_match(res, "not_smsa\\s+-?\\.?1886592\\s+\\.0317801\\s+-5\\.94\\s+0\\.000\\s+-?\\.?2509471\\s+-?\\.?1263712")
  expect_manual_output_match(res, "1\\.south\\s+-1\\.422292\\s+\\.3949381\\s+-3\\.60\\s+0\\.000\\s+-2\\.196356\\s+-?\\.?648227")
  expect_manual_output_match(res, "year\\s+-?\\.?0133007\\s+\\.0049576\\s+-2\\.68\\s+0\\.007\\s+-?\\.?0230174\\s+-?\\.?0035839")
  expect_manual_output_match(res, "south#c\\.year")
  expect_manual_output_match(res, "1\\s+\\.0105659\\s+\\.0049234\\s+2\\.15\\s+0\\.032\\s+\\.0009161\\s+\\.0202157")
  expect_manual_output_match(res, "_cons\\s+-1\\.219801\\s+\\.2952374\\s+-4\\.13\\s+0\\.000\\s+-1\\.798455\\s+-?\\.?6411462")

  # Example 2: union, clustered.
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s*=\\s*160\\.76")
  expect_manual_output_match(res, "Log pseudolikelihood =\\s*-13540\\.607")
  expect_manual_output_match(res, "adjusted for 4,434 clusters in idcode")
  expect_manual_output_match(res, "age\\s+\\.0185346\\s+\\.0084873\\s+2\\.18\\s+0\\.029\\s+\\.0018999\\s+\\.0351694")
  expect_manual_output_match(res, "grade\\s+\\.0452772\\s+\\.0125776\\s+3\\.60\\s+0\\.000\\s+\\.0206255\\s+\\.069929")
  expect_manual_output_match(res, "not_smsa\\s+-?\\.?1886592\\s+\\.0642068\\s+-2\\.94\\s+0\\.003\\s+-?\\.?3145021\\s+-?\\.?0628162")
  expect_manual_output_match(res, "1\\.south\\s+-1\\.422292\\s+\\.506517\\s+-2\\.81\\s+0\\.005\\s+-2\\.415047\\s+-?\\.?4295365")
  expect_manual_output_match(res, "year\\s+-?\\.?0133007\\s+\\.0090628\\s+-1\\.47\\s+0\\.142\\s+-?\\.?0310633\\s+\\.004462")
  expect_manual_output_match(res, "1\\s+\\.0105659\\s+\\.0063175\\s+1\\.67\\s+0\\.094\\s+-?\\.?0018162\\s+\\.022948")
  expect_manual_output_match(res, "_cons\\s+-1\\.219801\\s+\\.5175129\\s+-2\\.36\\s+0\\.018\\s+-2\\.234107\\s+-?\\.?2054942")
})

test_that("cloglog: R oracle reproduces manual examples 1 and 2", {
  fit_cloglog <- function(X, y, cluster = NULL) {
    nll <- function(b) {
      eta <- as.numeric(X %*% b)
      p <- 1 - exp(-exp(eta))
      -sum(y * log(p) + (1 - y) * log(1 - p))
    }
    grad <- function(b) {
      eta <- as.numeric(X %*% b)
      lam <- exp(eta)
      p <- 1 - exp(-lam)
      -colSums(X * ifelse(y == 1, lam * (1 - p) / p, -lam))
    }
    fit_glm <- glm(y ~ 0 + X, family = binomial(link = "cloglog"))
    o <- optim(unname(coef(fit_glm)), nll, grad, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 1000))
    b <- o$par
    eta <- as.numeric(X %*% b)
    lam <- exp(eta)
    p <- 1 - exp(-lam)
    h <- ifelse(y == 1, lam * (1 - p) * (p - lam) / p^2, -lam)
    H <- t(X) %*% (X * h)
    V <- solve(-H)
    S <- X * ifelse(y == 1, lam * (1 - p) / p, -lam)
    B <- crossprod(S)
    if (!is.null(cluster)) {
      B <- matrix(0, ncol(X), ncol(X))
      for (g in unique(cluster)) {
        idx <- which(cluster == g)
        sg <- colSums(S[idx, , drop = FALSE])
        B <- B + tcrossprod(sg)
      }
    } else {
      # Stata's robust ML variance uses the observed information and N/(N-1).
      B <- B * length(y) / (length(y) - 1)
    }
    list(coef = b, ll = -o$value, se = sqrt(diag(V)),
         vcov = V, robust_se = sqrt(diag(V %*% B %*% V)),
         convergence = o$convergence)
  }

  auto <- manual_auto_df()
  X <- cbind(1, as.numeric(auto$weight), as.numeric(auto$mpg))
  y <- as.numeric(auto$foreign)
  f <- fit_cloglog(X, y)
  expect_equal(f$convergence, 0)
  expect_equal(unname(f$coef), c(10.09694, -0.0029153, -0.1422911),
               tolerance = 2e-4)
  expect_equal(f$ll, -27.742769, tolerance = 5e-5)
  expect_equal(unname(f$se), c(3.351841, 0.0006974, 0.076387),
               tolerance = 5e-4)
  expect_equal(unname(f$robust_se), c(4.317305, 0.0007484, 0.1102466),
               tolerance = 5e-3)

  u <- haven::read_dta(manual_data_path("union"))
  y_u <- as.numeric(u$union)
  X_u <- cbind(1, u$age, u$grade, u$not_smsa, u$south, u$year,
               u$south * as.numeric(u$year))
  fu <- fit_cloglog(X_u, y_u)
  expect_equal(fu$convergence, 0)
  expect_equal(unname(fu$coef),
               c(-1.219801, 0.0185346, 0.0452772, -0.1886592,
                 -1.422292, -0.0133007, 0.0105659), tolerance = 5e-4)
  expect_equal(fu$ll, -13540.607, tolerance = 5e-2)
  expect_equal(unname(fu$se),
               c(0.2952374, 0.0043616, 0.0057125, 0.0317801,
                 0.3949381, 0.0049576, 0.0049234), tolerance = 5e-4)

  fuc <- fit_cloglog(X_u, y_u, cluster = as.numeric(u$idcode))
  expect_equal(unname(fuc$robust_se),
               c(0.5175129, 0.0084873, 0.0125776, 0.0642068,
                 0.506517, 0.0090628, 0.0063175), tolerance = 2e-4)
})

test_that("cloglog: manual example 2 xtcloglog population-averaged comparison", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "xtcloglog union age grade not_smsa south##c.year, pa nolog"
    ),
    data = "union"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE population-averaged model\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(res, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(res, "Family:\\s+Binomial")
  expect_manual_output_match(res, "Link:\\s+Complementary log- ?log\\s+min\\s*=\\s*1")
  expect_manual_output_match(res, "Correlation:\\s+exchangeable\\s+avg\\s*=\\s*5\\.9")
  expect_manual_output_match(res, "max\\s*=\\s*12")
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s*=\\s*234\\.66")
  expect_manual_output_match(res, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "age\\s+\\.0153737\\s+\\.0081156\\s+1\\.89\\s+0\\.058\\s+-?\\.?0005326\\s+\\.03128")
  expect_manual_output_match(res, "grade\\s+\\.0549518\\s+\\.0095093\\s+5\\.78\\s+0\\.000\\s+\\.0363139\\s+\\.0735897")
  expect_manual_output_match(res, "not_smsa\\s+-?\\.?1045232\\s+\\.0431082\\s+-2\\.42\\s+0\\.015\\s+-?\\.?1890138\\s+-?\\.?0200326")
  expect_manual_output_match(res, "^\\s*south\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s+-1\\.714868\\s+\\.3384558\\s+-5\\.07\\s+0\\.000\\s+-2\\.378229\\s+-1\\.051507")
  expect_manual_output_match(res, "year\\s+-?\\.?0115881\\s+\\.0084125\\s+-1\\.38\\s+0\\.168\\s+-?\\.?0280763\\s+\\.0049001")
  expect_manual_output_match(res, "south#c\\.year")
  expect_manual_output_match(res, "1\\.south#c\\.year\\s+\\.0149796\\s+\\.0041687\\s+3\\.59\\s+0\\.000\\s+\\.0068091\\s+\\.0231501")
  expect_manual_output_match(res, "_cons\\s+-1\\.488278\\s+\\.4468005\\s+-3\\.33\\s+0\\.001\\s+-2\\.363991\\s+-?\\.?6125652")
})
