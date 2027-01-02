# Load necessary packages
library(ggplot2)

# Input the data
data <- data.frame(
  d = c(rep(0, 20), rep(1, 20)),
  y = c(0.22, -0.87, -2.39, -1.79, 0.37, -1.54, 1.28, -0.31, -0.74, 1.72,
        0.38, -0.17, -0.62, -1.10, 0.30, 0.15, 2.30, 0.19, -0.50, -0.09,
        -5.13, -2.19, -2.43, -3.83, 0.50, -3.25, 4.32, 1.63, 5.18, -0.43,
        7.11, 4.87, -3.10, -5.81, 3.76, 6.31, 2.58, 0.07, 5.76, 3.50)
)

# Compare the two empirical CDFs at the pooled outcomes
control <- data$y[data$d == 0]
treatment <- data$y[data$d == 1]
control_cdf <- ecdf(control)
treatment_cdf <- ecdf(treatment)
outcomes <- sort(unique(data$y))
gap_at <- outcomes[which.max(abs(control_cdf(outcomes) - treatment_cdf(outcomes)))]
control_at_gap <- control_cdf(gap_at)
treatment_at_gap <- treatment_cdf(gap_at)

data$group <- factor(data$d, levels = c(1, 0), labels = c("Treatment", "Control"))
plot <- ggplot(data, aes(x = y, color = group, linetype = group)) +
  stat_ecdf(linewidth = 0.95) +
  annotate("segment", x = gap_at, xend = gap_at,
           y = treatment_at_gap, yend = control_at_gap, linewidth = 0.55) +
  annotate("text", x = gap_at + 0.25,
           y = 0.2 * min(control_at_gap, treatment_at_gap) +
             0.8 * max(control_at_gap, treatment_at_gap), hjust = 0,
           label = sprintf("KS statistic = %.2f", abs(control_at_gap - treatment_at_gap))) +
  scale_color_manual(values = c(Treatment = "#b2262d", Control = "#23589d")) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  labs(title = "Kolmogorov-Smirnov Test Statistic",
       x = "Outcome", y = "Empirical CDF", color = NULL, linetype = NULL) +
  theme_classic(base_size = 14) +
  theme(legend.position = "bottom")
print(plot)

ks_test <- ks.test(control, treatment, exact = TRUE)
print(ks_test)

