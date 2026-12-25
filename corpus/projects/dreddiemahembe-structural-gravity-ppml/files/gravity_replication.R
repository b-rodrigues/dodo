# ==============================================================================
# gravity_replication.R
# Structural gravity in R: replication of Chapter 1 of
#   Yotov, Piermartini, Monteiro & Larch (2016), An Advanced Guide to Trade
#   Policy Analysis: The Structural Gravity Model. WTO/UNCTAD.
#
#   Exercise 1: traditional gravity, from OLS to PPML         (4 models)
#   Exercise 2: effects of regional trade agreements (RTAs)   (7 models)
#
# Data:       data/gravity_ch1_yotov2016.dta (the same file the do-file reads)
# Stata twin: gravity_replication.do
# Tested:     R 4.5, fixest 0.14.2, data.table 1.18, haven 2.5 (Dec 2026)
# Author:     Edmore (Eddie) Mahembe
#
# PPML standard errors use ssc(K.adj = FALSE), the convention of Stata's
# ppmlhdfe and of the published tables. With it, every coefficient and
# standard error matches Stata to three decimals.
# ==============================================================================

# ---- 0. Setup ----------------------------------------------------------------
# Install the packages once, then leave this line commented out:
# install.packages(c("data.table", "fixest", "haven"))

library(data.table)   # data handling
library(fixest)       # feols() = reghdfe, fepois() = ppmlhdfe
library(haven)        # reads Stata .dta files

# Work in the folder that holds data/ (an RStudio Project does this for you);
# otherwise edit and uncomment the next line. Use forward slashes.
# setwd("C:/path/to/structural-gravity-ppml-replication")

dir.create("output", showWarnings = FALSE)

# ---- 1. Data preparation (common to both exercises) --------------------------
gravity <- as.data.table(zap_labels(read_dta("data/gravity_ch1_yotov2016.dta")))
dim(gravity)                                      # check: 99981 17

# 4-year intervals, as in the guide (Cheng and Wall, 2005)
gravity <- gravity[year %in% c(1986, 1990, 1994, 1998, 2002, 2006)]
nrow(gravity)                                     # check: 28566

gravity[, `:=`(
  ln_trade = log(trade),                          # -Inf when trade == 0
  ln_dist  = log(dist),
  domestic = exporter == importer
)]
sum(is.infinite(gravity$ln_trade))                # check: 2463 zero flows
sum(gravity$domestic)                             # check: 414

# Exporter-year and importer-year identifiers for the fixed effects
gravity[, exp_year := paste(exporter, year, sep = "_")]
gravity[, imp_year := paste(importer, year, sep = "_")]
uniqueN(gravity$exp_year)                         # check: 414

st <- ssc(K.adj = FALSE)   # small-sample convention of Stata's ppmlhdfe

# ==============================================================================
# EXERCISE 1: TRADITIONAL GRAVITY
# ==============================================================================
d <- copy(gravity)   # copy(): changes to d must not alter gravity

# Output Y_it and expenditure E_jt (both include domestic sales)
d[, y := sum(trade), by = .(exporter, year)]
d[, e := sum(trade), by = .(importer, year)]
d[, `:=`(ln_y = log(y), ln_e = log(e))]

# Remoteness indexes
d[, world := sum(trade), by = year]               # world output = world expenditure
d[, ln_rem_exp := log(sum(dist / (e / world))), by = .(exporter, year)]
d[, ln_rem_imp := log(sum(dist / (y / world))), by = .(importer, year)]

summary(d[, .(ln_y, ln_e, ln_rem_exp, ln_rem_imp)])

intl     <- d[domestic == FALSE]   # international flows, zeros included (PPML)
intl_pos <- intl[trade > 0]        # positive flows only (OLS: log(0) = -Inf)
nrow(intl); nrow(intl_pos)                        # check: 28152 and 25689

# (1) OLS, ignoring multilateral resistance
m1 <- feols(ln_trade ~ ln_dist + cntg + lang + clny + ln_y + ln_e,
            data = intl_pos, cluster = ~pair_id)

# (2) OLS with remoteness indexes
m2 <- feols(ln_trade ~ ln_dist + cntg + lang + clny + ln_y + ln_e +
              ln_rem_exp + ln_rem_imp,
            data = intl_pos, cluster = ~pair_id)

# (3) OLS with exporter-year and importer-year fixed effects
m3 <- feols(ln_trade ~ ln_dist + cntg + lang + clny | exp_year + imp_year,
            data = intl_pos, cluster = ~pair_id)

# (4) PPML with exporter-year and importer-year fixed effects (zeros kept)
m4 <- fepois(trade ~ ln_dist + cntg + lang + clny | exp_year + imp_year,
             data = intl, cluster = ~pair_id, ssc = st)

etable(m1, m2, m3, m4, digits = "r3", fitstat = ~ n)
etable(m1, m2, m3, m4, digits = "r3", fitstat = ~ n,
       file = "output/r_ex1_traditional_gravity.txt", replace = TRUE)

# Optional: the same model with fixest's default correction. The coefficients
# are identical; the standard errors are about 1.5% larger.
m4_default <- fepois(trade ~ ln_dist + cntg + lang + clny | exp_year + imp_year,
                     data = intl, cluster = ~pair_id)
etable(m4_default, m4, digits = 4)

# ==============================================================================
# EXERCISE 2: EFFECTS OF REGIONAL TRADE AGREEMENTS
# ==============================================================================
d2 <- copy(gravity)

# Pair fixed effect: all domestic pairs share one category (0), so the pair FE
# also absorbs the average international border effect
d2[, pair_fe := fifelse(domestic, 0, pair_id)]

# Home-sales fixed effect for model (3): one category per country's domestic
# sales, one shared category for all international flows
d2[, home_id := fifelse(domestic, exporter, "intl")]

# International-border-by-year dummies for model (7); 2006 is the reference
for (yy in seq(1986, 2002, 4)) {
  d2[, paste0("brdr_", yy) := as.integer(!domestic & year == yy)]
}

# Pairs that never trade in any year carry no information under pair FE
d2[, pair_total := sum(trade), by = pair_id]

uniqueN(d2$pair_fe); uniqueN(d2$home_id)          # check: 2347 and 70

intl2 <- d2[domestic == FALSE]
pfe   <- d2[pair_total > 0]

# (1) OLS, international trade only
r1 <- feols(ln_trade ~ ln_dist + cntg + lang + clny + rta | exp_year + imp_year,
            data = intl2[trade > 0], cluster = ~pair_id)

# (2) PPML, international trade only
r2 <- fepois(trade ~ ln_dist + cntg + lang + clny + rta | exp_year + imp_year,
             data = intl2, cluster = ~pair_id, ssc = st)

# (3) PPML with domestic trade flows
r3 <- fepois(trade ~ ln_dist + cntg + lang + clny + rta |
               exp_year + imp_year + home_id,
             data = d2, cluster = ~pair_id, ssc = st)

# (4) PPML with pair fixed effects: the three sets of fixed effects
r4 <- fepois(trade ~ rta | exp_year + imp_year + pair_fe,
             data = pfe, cluster = ~pair_id, ssc = st)

# (5) Reverse causality test: 4-year lead of RTA
r5 <- fepois(trade ~ rta + rta_lead4 | exp_year + imp_year + pair_fe,
             data = pfe, cluster = ~pair_id, ssc = st)

# (6) Phasing-in effects: 4-, 8- and 12-year lags
r6 <- fepois(trade ~ rta + rta_lag4 + rta_lag8 + rta_lag12 |
               exp_year + imp_year + pair_fe,
             data = pfe, cluster = ~pair_id, ssc = st)

# (7) Globalisation: international-border-by-year dummies
r7 <- fepois(trade ~ rta + rta_lag4 + rta_lag8 + rta_lag12 +
               brdr_1986 + brdr_1990 + brdr_1994 + brdr_1998 + brdr_2002 |
               exp_year + imp_year + pair_fe,
             data = pfe, cluster = ~pair_id, ssc = st)

etable(r1, r2, r3, r4, r5, r6, r7, digits = "r3", fitstat = ~ n)
etable(r1, r2, r3, r4, r5, r6, r7, digits = "r3", fitstat = ~ n,
       file = "output/r_ex2_rta_effects.txt", replace = TRUE)

# Total RTA effect: the sum of the RTA terms, with its standard error
# (the equivalent of Stata's lincom). Var(sum) = sum of all the elements
# of the coefficients' variance-covariance matrix.
total_effect <- function(m, terms) {
  b   <- coef(m)[terms]
  V   <- vcov(m)[terms, terms]
  est <- sum(b)
  c(estimate = est, se = sqrt(sum(V)), pct_change = 100 * (exp(est) - 1))
}

lags <- c("rta", "rta_lag4", "rta_lag8", "rta_lag12")
totals <- round(rbind(
  "(4) pair FE"       = total_effect(r4, "rta"),
  "(6) lags"          = total_effect(r6, lags),
  "(7) globalisation" = total_effect(r7, lags)
), 3)
totals
write.csv(totals, "output/r_total_rta_effects.csv")

# ------------------------------------------------------------------------------
# Expected results (published values; reproduced exactly in Stata and in R)
#   Ex.1 ln_dist:  -1.002 (0.027) | -1.185 (0.031) | -1.216 (0.038) | -0.841 (0.032)
#   Ex.2 rta:      -0.004 (0.054) | 0.191 (0.066) | 0.409 (0.069) | 0.557 (0.102)
#                   0.520 (0.086) | 0.291 (0.089) | 0.116 (0.087)
#   Total RTA effect: (6) 0.993 (0.094), +170% | (7) 0.475 (0.109), +61%
#   N: 25,689 (OLS) | 28,152 (PPML intl) | 28,566 (with domestic) | 28,482 (pair FE)
# ------------------------------------------------------------------------------
