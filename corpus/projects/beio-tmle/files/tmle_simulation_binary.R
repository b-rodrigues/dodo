# tmle_simulation_binary.R: Monte Carlo for the log-scale RR and OR intervals
# =============================================================================
# Companion of tmle_simulation.R. It checks the 95% confidence intervals of the
# risk ratio (RR) and the odds ratio (OR), built on the log scale from the
# influence function, when the outcome is binary.
#
# ADEMP
#   Aims    : bias of log RR and log OR, and coverage of their 95% intervals.
#   DGP     : W1, W2 ~ N(0,1); A ~ Bernoulli(logit = -0.5 + 0.8 W1 + 0.8 W2);
#             Y ~ Bernoulli(logit = -2.6 + 1.3 A + 0.6 W1 + 0.6 W2).
#   Estimand: log RR and log OR of psi1 = E[Y(1)] and psi0 = E[Y(0)]
#             (marginal), computed by numerical integration.
#   Methods : manual TMLE with the two-parameter fluctuation, as in the tmle and
#             eltmle packages; 4 misspecification scenarios. The plug-in
#             (g-computation) estimator is the comparator.
#   Perf.   : bias, empirical SD, mean SE, SE/SD ratio, coverage, MCSE.
#
# Each replicate analyses the same data set under the four scenarios.
# Usage: Rscript tmle_simulation_binary.R     (one or two minutes)
# =============================================================================

# ---------------------------------------------------------------------------
# 1. Setup
# ---------------------------------------------------------------------------
set.seed(20261222)               # seed once at top (YYYYMMDD)

N_REP <- 5000                    # Monte Carlo replicates
n     <- 1000                    # sample size per replicate
Z     <- qnorm(0.975)

out_dir <- "_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

b0 <- -2.6; bA <- 1.3; bW <- 0.6 # outcome model

# ---------------------------------------------------------------------------
# 2. Data-generating process and true values
# ---------------------------------------------------------------------------
generate_data <- function(n) {
  W1 <- rnorm(n)
  W2 <- rnorm(n)
  A  <- rbinom(n, 1, plogis(-0.5 + 0.8 * W1 + 0.8 * W2))
  Y  <- rbinom(n, 1, plogis(b0 + bA * A + bW * W1 + bW * W2))
  data.frame(W1 = W1, W2 = W2, A = A, Y = Y)
}

# W1 + W2 ~ N(0, 2), so each marginal risk is a one-dimensional integral
true_risk <- function(a) {
  integrate(function(u) plogis(b0 + bA * a + bW * u) * dnorm(u, sd = sqrt(2)),
            -Inf, Inf, rel.tol = 1e-10)$value
}
psi1  <- true_risk(1)
psi0  <- true_risk(0)
truth <- c(logRR = log(psi1 / psi0), logOR = qlogis(psi1) - qlogis(psi0))

# ---------------------------------------------------------------------------
# 3. Estimator: manual TMLE (binary outcome, two-parameter fluctuation)
# ---------------------------------------------------------------------------
bound <- function(p) pmin(pmax(p, 1e-6), 1 - 1e-6)

# initial fits: main-effects logistic models, with W2 or without it
fit_Q <- function(d, correct) {
  X  <- if (correct) cbind(1, d$A, d$W1, d$W2) else cbind(1, d$A, d$W1)
  b  <- glm.fit(X, d$Y, family = binomial())$coefficients
  X1 <- X; X1[, 2] <- 1
  X0 <- X; X0[, 2] <- 0
  list(Q1 = bound(plogis(drop(X1 %*% b))), Q0 = bound(plogis(drop(X0 %*% b))))
}
fit_g <- function(d, correct) {
  X <- if (correct) cbind(1, d$W1, d$W2) else cbind(1, d$W1)
  g <- glm.fit(X, d$A, family = binomial())$fitted.values
  pmin(pmax(g, 0.025), 0.975)
}

estimate_ratios <- function(d, Q, g) {
  A <- d$A; Y <- d$Y
  # targeting step: one parameter per arm
  QA  <- ifelse(A == 1, Q$Q1, Q$Q0)
  fl  <- glm.fit(cbind(A / g, (1 - A) / (1 - g)), Y, offset = qlogis(QA),
                 family = binomial())
  eps <- fl$coefficients
  Q1s <- plogis(qlogis(Q$Q1) + eps[1] / g)
  Q0s <- plogis(qlogis(Q$Q0) + eps[2] / (1 - g))
  p1  <- mean(Q1s)
  p0  <- mean(Q0s)

  # influence function values of the two risks, then of log RR and log OR
  D1  <- A / g * (Y - Q1s) + Q1s - p1
  D0  <- (1 - A) / (1 - g) * (Y - Q0s) + Q0s - p0
  DRR <- D1 / p1 - D0 / p0
  DOR <- D1 / (p1 * (1 - p1)) - D0 / (p0 * (1 - p0))

  c(logRR = log(p1 / p0), logOR = qlogis(p1) - qlogis(p0),
    seRR = sqrt(var(DRR) / length(Y)), seOR = sqrt(var(DOR) / length(Y)),
    plugRR = log(mean(Q$Q1) / mean(Q$Q0)),
    plugOR = qlogis(mean(Q$Q1)) - qlogis(mean(Q$Q0)),
    converged = as.integer(fl$converged && all(is.finite(eps))))
}

scenarios <- data.frame(
  name = c("Q correct, g correct",
           "Q correct, g misspecified",
           "Q misspecified, g correct",
           "Q misspecified, g misspecified"),
  Q = c(TRUE, TRUE, FALSE, FALSE),
  g = c(TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

# ---------------------------------------------------------------------------
# 4. Run
# ---------------------------------------------------------------------------
run_replicate <- function() {
  d  <- generate_data(n)
  Qf <- list(`TRUE` = fit_Q(d, TRUE), `FALSE` = fit_Q(d, FALSE))
  gf <- list(`TRUE` = fit_g(d, TRUE), `FALSE` = fit_g(d, FALSE))
  t(mapply(function(q, g) estimate_ratios(d, Qf[[as.character(q)]], gf[[as.character(g)]]),
           scenarios$Q, scenarios$g))
}

if (!exists("SKIP_RUN")) {
  sims <- replicate(N_REP, run_replicate())      # scenario x result x replicate

  # -------------------------------------------------------------------------
  # 5. Summarise and save
  # -------------------------------------------------------------------------
  summarise_one <- function(s, m) {
    est <- sims[s, paste0("log", m), ]
    se  <- sims[s, paste0("se", m), ]
    tr  <- truth[[paste0("log", m)]]
    cov <- mean(abs(est - tr) < Z * se)
    data.frame(scenario = scenarios$name[s], measure = m, n_reps = N_REP,
               converged = sum(sims[s, "converged", ]), true_log = tr,
               mean_log = mean(est), bias_log = mean(est) - tr,
               emp_sd = sd(est), mean_se = mean(se), se_sd_ratio = mean(se) / sd(est),
               coverage = cov, mcse_bias = sd(est) / sqrt(N_REP),
               mcse_cov = sqrt(cov * (1 - cov) / N_REP),
               bias_log_plugin = mean(sims[s, paste0("plug", m), ]) - tr)
  }
  summ <- do.call(rbind, lapply(c("RR", "OR"), function(m)
    do.call(rbind, lapply(seq_len(nrow(scenarios)), summarise_one, m = m))))

  cat(sprintf("True risks: %.4f and %.4f; RR = %.3f, OR = %.3f\n",
              psi1, psi0, exp(truth[["logRR"]]), exp(truth[["logOR"]])))
  print(summ, digits = 3, row.names = FALSE)
  write.csv(summ, file.path(out_dir, "simulation_binary_summary.csv"), row.names = FALSE)
  cat(sprintf("\nSaved outputs to %s/\n", out_dir))
}
