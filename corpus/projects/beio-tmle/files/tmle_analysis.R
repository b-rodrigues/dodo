# tmle_analysis.R: TMLE for the effect of smoking cessation on weight (NHEFS)
# =============================================================================
# Reproduces the R results of the article: the ATE on weight change, and the
# risk ratio (RR) and odds ratio (OR) for a weight gain of 10 kg or more.
#
# ANALYSIS
#   Aims       : estimate the effect of quitting smoking on weight, 1971-1982.
#   Data       : causaldata::nhefs_complete (public; complete cases, n = 1566).
#   Exposure   : A = qsmk (1 = quit smoking, 0 = kept smoking).
#   Outcomes   : wt82_71 (weight change, kg) for the ATE;
#                gain10 = 1 if wt82_71 >= 10 kg for the RD, RR and OR.
#   Confounders: W = nine baseline covariates measured before the exposure.
#   Estimands  : ATE = E[Y(1)] - E[Y(0)]; RR = psi1 / psi0;
#                OR = odds(psi1) / odds(psi0), with psi_a = E[Y(a)].
#   Assumptions: consistency, positivity, conditional exchangeability (no
#                unmeasured confounding), no interference.
#   Methods    : TMLE (tmle package) with Super Learner for the outcome model Q
#                and the propensity model g; influence functions of log RR and
#                log OR by hand; E-values for unmeasured confounding.
#
# Usage: Rscript tmle_analysis.R
# =============================================================================

# ---------------------------------------------------------------------------
# 1. Setup
# ---------------------------------------------------------------------------
suppressMessages(library(tmle))
suppressMessages(library(SuperLearner))
suppressMessages(library(causaldata))

SEED    <- 20261219              # set before every fit (YYYYMMDD)
G_BOUND <- 0.025                 # truncates g to [0.025, 0.975]
GAIN_KG <- 10                    # threshold of the binary outcome (kg)

out_dir <- "_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Super Learner library, used for both Q and g
#   SL.mean   : overall mean (null model); keeps the ensemble well defined when
#               the other candidates have the same cross-validated risk
#   SL.glm    : linear or logistic regression (parametric model)
#   SL.glmnet : penalised regression (lasso)
#   SL.ranger : random forest (flexible machine learning)
sl_lib <- c("SL.mean", "SL.glm", "SL.glmnet", "SL.ranger")

# ---------------------------------------------------------------------------
# 2. Data
# ---------------------------------------------------------------------------
d <- causaldata::nhefs_complete

W_vars <- c("sex", "race", "age", "school", "smokeintensity",
            "smokeyrs", "exercise", "active", "wt71")

n      <- nrow(d)
A      <- d$qsmk
W      <- d[, W_vars]
Y      <- d$wt82_71                       # continuous outcome (kg)
gain10 <- as.integer(Y >= GAIN_KG)        # binary outcome

crude_ate <- mean(Y[A == 1]) - mean(Y[A == 0])
crude_rr  <- mean(gain10[A == 1]) / mean(gain10[A == 0])

cat(sprintf("N = %d (quit smoking: %d, kept smoking: %d)\n",
            n, sum(A == 1), sum(A == 0)))
cat("\nWeight change (kg) by exposure group:\n")
print(t(sapply(split(Y, A), function(y) c(n = length(y), mean = mean(y), sd = sd(y)))),
      digits = 4)
cat(sprintf("Crude difference: %.3f kg\n", crude_ate))
cat(sprintf("\nWeight gain of %d kg or more: %d of %d quitters (%.1f%%), %d of %d non-quitters (%.1f%%)\n",
            GAIN_KG,
            sum(gain10[A == 1]), sum(A == 1), 100 * mean(gain10[A == 1]),
            sum(gain10[A == 0]), sum(A == 0), 100 * mean(gain10[A == 0])))
cat(sprintf("Crude risk ratio: %.2f\n", crude_rr))

# ---------------------------------------------------------------------------
# 3. Functions
# ---------------------------------------------------------------------------
# TMLE with Super Learner for Q and g. The seed is set before each fit, so the
# cross-validation folds are the same for every outcome and each result can be
# reproduced on its own.
fit_tmle <- function(y, family) {
  set.seed(SEED)
  tmle(Y = y, A = A, W = W,
       Q.SL.library = sl_lib, g.SL.library = sl_lib,
       gbound = G_BOUND, family = family)
}

# Wald 95% CI from an influence function D. With log_scale = TRUE, est is on the
# log scale, and the estimate and its limits are returned exponentiated.
wald_ci <- function(est, D, log_scale) {
  se  <- sqrt(var(D) / length(D))
  z   <- qnorm(0.975)
  out <- c(est = est, lower = est - z * se, upper = est + z * se)
  if (log_scale) out <- exp(out)
  c(out, se = se)
}

# E-value of a risk ratio >= 1 (VanderWeele & Ding 2017)
evalue <- function(rr) rr + sqrt(rr * (rr - 1))

# ---------------------------------------------------------------------------
# 4. ATE: weight change in kg
# ---------------------------------------------------------------------------
fit_ate <- fit_tmle(Y, family = "gaussian")

ate    <- fit_ate$estimates$ATE$psi
ate_se <- sqrt(fit_ate$estimates$ATE$var.psi)    # influence-function SE
ate_ci <- fit_ate$estimates$ATE$CI

cat("\n--- ATE (kg) ---\n")
cat(sprintf("ATE = %.3f, SE = %.3f, 95%% CI = (%.3f, %.3f)\n",
            ate, ate_se, ate_ci[1], ate_ci[2]))

# ---------------------------------------------------------------------------
# 5. Positivity and Super Learner weights
# ---------------------------------------------------------------------------
# Values of g near 0 or 1 give very large weights and an unstable variance.
g1 <- fit_ate$g$g1W

cat("\n--- Positivity: estimated P(A = 1 | W) ---\n")
cat(sprintf("min = %.4f, mean = %.4f, max = %.4f; at the truncation bounds: %d\n",
            min(g1), mean(g1), max(g1),
            sum(g1 <= G_BOUND | g1 >= 1 - G_BOUND)))

sl_weights <- data.frame(learner = sl_lib,
                         Q       = unname(fit_ate$Qinit$coef),
                         g       = unname(fit_ate$g$coef))

cat("\n--- Super Learner weights ---\n")
print(sl_weights, digits = 3, row.names = FALSE)

# ---------------------------------------------------------------------------
# 6. ATE on the [0, 1] scale
# ---------------------------------------------------------------------------
# With Ys = (Y - lo) / (hi - lo), the ATE and its SE return to kg when they are
# multiplied by (hi - lo). This holds for the ATE only: the RR and the OR of a
# rescaled outcome depend on lo and hi, so section 7 uses a binary outcome.
lo <- min(Y); hi <- max(Y)
fit_scaled <- fit_tmle((Y - lo) / (hi - lo), family = "gaussian")

ate_scaled <- fit_scaled$estimates$ATE$psi
se_scaled  <- sqrt(fit_scaled$estimates$ATE$var.psi)

cat("\n--- ATE on the [0, 1] scale ---\n")
cat(sprintf("Outcome range: (%.3f, %.3f) kg\n", lo, hi))
cat(sprintf("Scaled ATE = %.5f, SE = %.5f; back in kg: ATE = %.3f, SE = %.3f\n",
            ate_scaled, se_scaled, ate_scaled * (hi - lo), se_scaled * (hi - lo)))

# ---------------------------------------------------------------------------
# 7. RD, RR and OR: weight gain of 10 kg or more
# ---------------------------------------------------------------------------
fit_bin <- fit_tmle(gain10, family = "binomial")

# targeted predictions and counterfactual risks
g1_bin <- fit_bin$g$g1W
Q0s    <- fit_bin$Qstar[, 1]
Q1s    <- fit_bin$Qstar[, 2]
psi1   <- mean(Q1s)
psi0   <- mean(Q0s)

# influence functions of psi1 and psi0 (their means should be 0)
D1 <- A / g1_bin * (gain10 - Q1s) + Q1s - psi1
D0 <- (1 - A) / (1 - g1_bin) * (gain10 - Q0s) + Q0s - psi0

# delta method: influence functions of the RD, log RR and log OR
rr_or <- rbind(
  RD = wald_ci(psi1 - psi0, D1 - D0, log_scale = FALSE),
  RR = wald_ci(log(psi1 / psi0), D1 / psi1 - D0 / psi0, log_scale = TRUE),
  OR = wald_ci(qlogis(psi1) - qlogis(psi0),
               D1 / (psi1 * (1 - psi1)) - D0 / (psi0 * (1 - psi0)),
               log_scale = TRUE)
)

# the same estimands as reported by the tmle package
pkg <- t(sapply(fit_bin$estimates[c("ATE", "RR", "OR")],
                function(e) c(est = e$psi, lower = e$CI[1], upper = e$CI[2])))
rownames(pkg) <- rownames(rr_or)

cat(sprintf("\n--- Weight gain of %d kg or more ---\n", GAIN_KG))
cat(sprintf("Risk if all quit = %.4f, risk if none quit = %.4f\n", psi1, psi0))
cat(sprintf("Mean influence function: D1 = %.1e, D0 = %.1e\n", mean(D1), mean(D0)))
cat("\nBy hand (se is on the log scale for RR and OR):\n")
print(round(rr_or, 4))
cat("\ntmle package:\n")
print(round(pkg, 4))

# ---------------------------------------------------------------------------
# 8. Sensitivity to unmeasured confounding: E-values
# ---------------------------------------------------------------------------
# Continuous outcome: with delta = ATE / SD(Y), RR is approximated by
# exp(0.91 * delta) (Chinn 2000; Linden et al. 2020). Binary outcome: the RR is
# used directly. The second value of each pair refers to the lower CI limit,
# the one closest to the null.
delta <- ate / sd(Y)

evalues <- data.frame(
  outcome = c("Weight change (kg)", sprintf("Weight gain >= %d kg", GAIN_KG)),
  RR      = c(exp(0.91 * delta), rr_or["RR", "est"]),
  E_point = c(evalue(exp(0.91 * delta)), evalue(rr_or["RR", "est"])),
  E_lower = c(evalue(exp(0.91 * ate_ci[1] / sd(Y))), evalue(rr_or["RR", "lower"]))
)

cat("\n--- E-values ---\n")
cat(sprintf("Standardised ATE = %.3f\n", delta))
print(evalues, digits = 3, row.names = FALSE)

# ---------------------------------------------------------------------------
# 9. Save
# ---------------------------------------------------------------------------
summ <- data.frame(
  estimand = c("ATE (kg)", rownames(rr_or)),
  outcome  = evalues$outcome[c(1, 2, 2, 2)],
  crude    = c(crude_ate, mean(gain10[A == 1]) - mean(gain10[A == 0]), crude_rr,
               exp(qlogis(mean(gain10[A == 1])) - qlogis(mean(gain10[A == 0])))),
  est      = c(ate, rr_or[, "est"]),
  se       = c(ate_se, rr_or[, "se"]),       # log scale for RR and OR
  lower    = c(ate_ci[1], rr_or[, "lower"]),
  upper    = c(ate_ci[2], rr_or[, "upper"]),
  E_point  = c(evalues$E_point[1], NA, evalues$E_point[2], NA),
  E_lower  = c(evalues$E_lower[1], NA, evalues$E_lower[2], NA)
)

saveRDS(list(fit_ate = fit_ate, fit_scaled = fit_scaled, fit_bin = fit_bin,
             sl_weights = sl_weights, summary = summ),
        file = file.path(out_dir, "analysis_raw.rds"))
write.csv(summ, file = file.path(out_dir, "analysis_summary.csv"), row.names = FALSE)
write.csv(sl_weights, file = file.path(out_dir, "analysis_sl_weights.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat(sprintf("\nSaved outputs to %s/\n", out_dir))
