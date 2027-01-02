# Shared R reference implementation for the book oracle cases.
# R (lm) is the independent reference; Dodo is compared against it directly,
# and it is itself compared against the Python-computed expected.json.

bx_dir <- function(case) {
  file.path(repo_root(), "tests", "r", "testthat", "book-oracles", case)
}
bx_exp <- function(case) {
  jsonlite::fromJSON(file.path(bx_dir(case), "expected.json"), simplifyVector = FALSE)
}
bx_data <- function(case, file) {
  p <- file.path(bx_dir(case), file)
  testthat::skip_if_not(file.exists(p), paste(file, "not present"))
  d <- haven::read_dta(p)
  as.data.frame(lapply(d, function(x) if (inherits(x, "haven_labelled")) as.numeric(x) else x))
}

# Round-trip through IEEE single precision: Stata's default storage for
# `generate` is float, so generated variables lose precision.
bx_float <- function(x) {
  x <- as.double(x)
  readBin(writeBin(x, raw(), size = 4L), "double", n = length(x), size = 4L)
}

# lm fit -> list shaped like an expected.json model block (Stata naming).
bx_lm_block <- function(fit) {
  s <- summary(fit)
  cf <- coef(s)
  rownames(cf)[rownames(cf) == "(Intercept)"] <- "_cons"
  rownames(cf)[rownames(cf) == "I(age^2)"] <- "c.age#c.age"
  fv <- fitted(fit)
  list(
    N = nobs(fit), df_r = fit$df.residual, r2 = s$r.squared, r2_a = s$adj.r.squared,
    rmse = s$sigma, F = unname(s$fstatistic[["value"]]),
    rss = sum(residuals(fit)^2), mss = sum((fv - mean(fv))^2),
    coefficients = lapply(setNames(rownames(cf), rownames(cf)), function(v) {
      list(coef = cf[v, "Estimate"], se = cf[v, "Std. Error"], t = cf[v, "t value"])
    })
  )
}

# Float-aware R reference models for each OLS case, in do-file order.
bx_r_blocks <- function(case) {
  blk <- function(...) lapply(list(...), bx_lm_block)
  switch(case,
    adkins_hill_ch02_food_regression = {
      d <- bx_data(case, "food.dta")
      blk(lm(food_exp ~ income, d))
    },
    adkins_hill_ch04_log_wage_education = {
      d <- bx_data(case, "cps_small.dta")
      d$lwage <- bx_float(log(d$wage))
      blk(lm(lwage ~ educ, d))
    },
    adkins_hill_ch04_wheat_yield = {
      d <- bx_data(case, "wa-wheat.dta")
      d$yield <- d$greenough
      d$timecube <- bx_float(d$time^3 / 1e6)
      blk(lm(yield ~ time, d), lm(yield ~ timecube, d))
    },
    baum_itsp2_housing_regression = {
      d <- bx_data(case, "hprice2a.dta")
      blk(lm(price ~ nox + dist + rooms + stratio + proptax, d))
    },
    baum_itsp2_quadratic_age = {
      d <- bx_data(case, "fem2.dta")
      blk(lm(weight ~ age + I(age^2), d))
    },
    baum_itsp2_deaths_regression = {
      d <- bx_data(case, "un.dta")
      blk(lm(deaths ~ duration + troop, d))
    },
    kohler_kreuter_daus4_income_models = {
      d <- bx_data(case, "data1.dta")
      d$men <- as.numeric(!is.na(d$sex) & d$sex == 1)  # missing sex -> 0 in Stata
      d$emp[!is.na(d$emp) & d$emp == 5] <- NA
      for (k in sort(unique(d$emp[!is.na(d$emp)]))) {
        d[[paste0("emp", k)]] <- ifelse(is.na(d$emp), NA, as.numeric(d$emp == k))
      }
      d$age <- bx_float(2020 - d$ybirth)
      touse <- complete.cases(d[, c("men", "emp", "yedu", "age", "income")])
      d$age <- bx_float(d$age - mean(d$age[touse]))
      d$yedu <- bx_float(d$yedu - mean(d$yedu[touse]))  # yedu is stored as float
      d$menage <- bx_float(d$men * d$age)
      s <- d[touse, ]
      blk(lm(income ~ men + age, s),
          lm(income ~ men + age + emp2 + emp4 + yedu, s),
          lm(income ~ men + age + emp2 + emp4 + yedu + menage, s))
    },
    stop("no R reference for ", case)
  )
}
