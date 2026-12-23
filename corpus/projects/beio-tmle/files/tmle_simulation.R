# tmle_simulation.R: Monte Carlo for the double robustness of TMLE
# =============================================================================
# TMLE is consistent if the outcome model Q or the propensity model g is
# correct. It is biased only when both are wrong.
#
# ADEMP
#   Aims    : verify the double robustness of TMLE for the ATE.
#   DGP     : W1, W2 ~ N(0,1); A ~ Bernoulli(logit = -0.5 + 0.8 W1 + 0.8 W2);
#             Y = 1 + 2 A + W1 + W2 + eps, eps ~ N(0,1).
#   Estimand: ATE = E[Y(1)] - E[Y(0)].
#   Methods : manual TMLE (logistic fluctuation), with the plug-in
#             (g-computation) and IPW estimators as comparators on the same
#             data and nuisance fits; 4 misspecification scenarios.
#   Perf.   : bias, empirical SE, mean SE, SE/SD ratio, RMSE, coverage, MCSE.
#
# Usage: Rscript tmle_simulation.R
# =============================================================================

# ---------------------------------------------------------------------------
# 1. Setup
# ---------------------------------------------------------------------------
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))

set.seed(20261219)               # seed once at top (YYYYMMDD)

N_REP <- 1000                    # Monte Carlo replicates
n     <- 1000                    # sample size per replicate
N_POP <- 1e6                     # population size for the true ATE

out_dir <- "_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# institutional palette (r-code-conventions.md)
primary_blue   <- "#012169"
primary_gold   <- "#f2a900"
accent_gray    <- "#525252"
positive_green <- "#15803d"
negative_red   <- "#b91c1c"

theme_custom <- function(base_size = 14) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title        = element_text(face = "bold", color = primary_blue),
      legend.position   = "bottom",
      panel.grid.minor  = element_blank(),
      axis.text         = element_text(color = accent_gray),
      axis.title        = element_text(color = accent_gray)
    )
}

# ---------------------------------------------------------------------------
# 2. Data-generating process
# ---------------------------------------------------------------------------
generate_data <- function(n) {
  W1 <- rnorm(n)
  W2 <- rnorm(n)
  A  <- rbinom(n, 1, plogis(-0.5 + 0.8 * W1 + 0.8 * W2))
  Y  <- 1 + 2 * A + W1 + W2 + rnorm(n)
  data.frame(W1 = W1, W2 = W2, A = A, Y = Y)
}

# ---------------------------------------------------------------------------
# 3. Population ATE (truth), independent of the estimator
# ---------------------------------------------------------------------------
# G-computation over a very large population: ATE = E[Y(1)] - E[Y(0)].
# The same eps is shared by both potential outcomes (same individual).
compute_population_ate <- function(n_pop = N_POP) {
  W1 <- rnorm(n_pop)
  W2 <- rnorm(n_pop)
  eps <- rnorm(n_pop)
  Y1 <- 1 + 2 * 1 + W1 + W2 + eps   # Y under A = 1
  Y0 <- 1 + 2 * 0 + W1 + W2 + eps   # Y under A = 0 (same eps)
  mean(Y1 - Y0)
}

# ---------------------------------------------------------------------------
# 4. Estimator: manual TMLE (continuous outcome)
# ---------------------------------------------------------------------------
# Q_correct / g_correct: use (W1, W2) or drop W2 from that model.
estimate_ate_tmle <- function(d, Q_correct, g_correct) {
  W  <- d[, c("W1", "W2")]
  WQ <- if (Q_correct) W else d[, "W1", drop = FALSE]
  Wg <- if (g_correct) W else d[, "W1", drop = FALSE]

  # outcome model Q(A, W) = E[Y | A, W]
  Qmod <- glm(Y ~ ., data = data.frame(Y = d$Y, A = d$A, WQ))
  Q1 <- predict(Qmod, newdata = data.frame(A = 1, WQ), type = "response")
  Q0 <- predict(Qmod, newdata = data.frame(A = 0, WQ), type = "response")

  # propensity model g(W) = P(A = 1 | W)
  gmod <- glm(A ~ ., data = data.frame(A = d$A, Wg), family = binomial())
  g <- predict(gmod, type = "response")
  g <- pmin(pmax(g, 0.025), 0.975)

  # fluctuation step (Y rescaled to [0, 1])
  H  <- d$A / g - (1 - d$A) / (1 - g)
  lo <- min(d$Y); hi <- max(d$Y)
  Ys  <- (d$Y - lo) / (hi - lo)
  QAs <- (ifelse(d$A == 1, Q1, Q0) - lo) / (hi - lo)
  QAs <- pmin(pmax(QAs, 1e-5), 1 - 1e-5)
  fluc <- suppressWarnings(
    glm(Ys ~ -1 + H + offset(qlogis(QAs)), family = binomial())
  )
  eps <- coef(fluc)["H"]

  # updated Q*
  Q1s <- pmin(pmax((Q1 - lo) / (hi - lo), 1e-5), 1 - 1e-5)
  Q0s <- pmin(pmax((Q0 - lo) / (hi - lo), 1e-5), 1 - 1e-5)
  Q1f <- plogis(qlogis(Q1s) + eps * (1 / g))       * (hi - lo) + lo
  Q0f <- plogis(qlogis(Q0s) - eps * (1 / (1 - g))) * (hi - lo) + lo
  QAf <- ifelse(d$A == 1, Q1f, Q0f)

  # ATE and influence-curve SE (fluctuated Q* in the residual)
  psi <- mean(Q1f - Q0f)
  D   <- (d$A / g - (1 - d$A) / (1 - g)) * (d$Y - QAf) + Q1f - Q0f - psi
  se  <- sqrt(var(D) / nrow(d))

  # comparators: same data, same nuisance fits (no random numbers used)
  plugin <- mean(Q1 - Q0)
  ipw    <- mean(d$A * d$Y / g - (1 - d$A) * d$Y / (1 - g))

  c(est = psi, se = se, plugin = plugin, ipw = ipw,
    converged = as.integer(is.finite(eps) && is.finite(psi) && is.finite(se)))
}

# ---------------------------------------------------------------------------
# 5. Run
# ---------------------------------------------------------------------------
pop_ate <- compute_population_ate()

scenarios <- data.frame(
  name = c("Q correct, g correct",
           "Q correct, g misspecified",
           "Q misspecified, g correct",
           "Q misspecified, g misspecified"),
  Q = c(TRUE, TRUE, FALSE, FALSE),
  g = c(TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

raw <- vector("list", nrow(scenarios))
for (s in seq_len(nrow(scenarios))) {
  est <- matrix(NA_real_, nrow = N_REP, ncol = 6,
                dimnames = list(NULL, c("scenario", "est", "se", "plugin", "ipw", "converged")))
  for (r in seq_len(N_REP)) {
    fit <- estimate_ate_tmle(generate_data(n), scenarios$Q[s], scenarios$g[s])
    est[r, ] <- c(s, fit)
  }
  raw[[s]] <- est
}
raw_df <- as.data.frame(do.call(rbind, raw))
raw_df$scenario <- scenarios$name[raw_df$scenario]

# ---------------------------------------------------------------------------
# 6. Summarise
# ---------------------------------------------------------------------------
summ <- raw_df %>%
  group_by(scenario) %>%
  summarise(
    n_reps      = n(),
    converged   = sum(converged),
    mean_est    = mean(est),
    bias        = mean(est) - pop_ate,
    emp_se      = sd(est),
    mean_se     = mean(se),
    se_sd_ratio = mean(se) / sd(est),
    rmse        = sqrt(mean((est - pop_ate)^2)),
    coverage    = mean((est - 1.96 * se < pop_ate) & (est + 1.96 * se > pop_ate)),
    mcse_bias   = sd(est) / sqrt(n_reps),
    mcse_cov    = sqrt(coverage * (1 - coverage) / n_reps),
    bias_plugin = mean(plugin) - pop_ate,
    bias_ipw    = mean(ipw) - pop_ate,
    sd_plugin   = sd(plugin),
    sd_ipw      = sd(ipw),
    .groups     = "drop"
  ) %>%
  mutate(
    pop_ate = pop_ate,
    group   = ifelse(bias > 0.05, "Both misspecified", "At least one correct")
  )

cat(sprintf("Population ATE (g-computation, n = %s): %.4f\n", format(N_POP, big.mark = ","), pop_ate))
print(as.data.frame(summ), digits = 4, row.names = FALSE)

saveRDS(list(pop_ate = pop_ate, raw = raw_df, summary = summ),
        file = file.path(out_dir, "simulation_raw.rds"))
write.csv(summ, file = file.path(out_dir, "simulation_summary.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 7. Figure
# ---------------------------------------------------------------------------
scenario_lab <- c("Q correct, g correct"          = "Q correct\ng correct",
                  "Q correct, g misspecified"     = "Q correct\ng wrong",
                  "Q misspecified, g correct"     = "Q wrong\ng correct",
                  "Q misspecified, g misspecified" = "Q wrong\ng wrong")
summ$scen_short <- factor(scenario_lab[summ$scenario],
                          levels = unname(scenario_lab))

p <- ggplot(summ, aes(x = scen_short, y = mean_est, color = group)) +
  geom_hline(yintercept = pop_ate, linetype = "dashed", color = accent_gray) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_est - 1.96 * emp_se,
                    ymax = mean_est + 1.96 * emp_se), width = 0.15) +
  geom_text(aes(y = mean_est + 1.96 * emp_se + 0.10,
                label = sprintf("bias = %.2f", bias)),
            size = 3.2, color = accent_gray, show.legend = FALSE) +
  scale_color_manual(values = c("At least one correct" = primary_blue,
                                "Both misspecified"    = negative_red)) +
  labs(title = "Double robustness of TMLE (Monte Carlo)",
       subtitle = sprintf("B = %d replicates, n = %d, population ATE = %.2f",
                          N_REP, n, pop_ate),
       x = NULL, y = "Estimated ATE", color = NULL) +
  theme_custom(base_size = 13)

ggsave(file.path(out_dir, "simulation_double_robustness.pdf"),
       plot = p, width = 8, height = 4.5, bg = "transparent")

cat(sprintf("\nSaved outputs to %s/\n", out_dir))
