# Load required libraries
library(dplyr)
library(MASS) # For mvrnorm
library(ggplot2)

# Function to perform one simulation iteration
match_bc <- function() {
  # Generate data
  n <- 5000
  n_treat <- 2500

  # Create treatment indicator
  data <- data.frame(
    treat = c(rep(0, n - n_treat), rep(1, n_treat))
  )

  # Generate covariates with poor pre-treatment fit
  data <- data |>
    mutate(
      age = ifelse(
        treat == 1,
        rnorm(n(), mean = 25, sd = 2.5),
        rnorm(n(), mean = 30, sd = 3)
      ),
      gpa = ifelse(
        treat == 1,
        rnorm(n(), mean = 1.76, sd = 0.5),
        rnorm(n(), mean = 2.3, sd = 0.75)
      )
    )

  # Center variables
  data$age <- scale(data$age, center = TRUE, scale = FALSE)
  data$gpa <- scale(data$gpa, center = TRUE, scale = FALSE)

  # Generate additional terms
  data <- data |>
    mutate(
      age_sq = age^2,
      gpa_sq = gpa^2,
      interaction = age * gpa,
      age_3 = age^3,
      gpa_3 = gpa^3
    )

  # Generate potential outcomes
  data <- data |>
    mutate(
      y0 = 15000 +
        10.25 * age +
        -10.5 * age_sq +
        1000 * gpa +
        -10.5 * gpa_sq +
        500 * interaction +
        rnorm(n(), 0, 5),
      y1 = y0 + 2500 + 100 * age + 1000 * gpa,
      delta = y1 - y0,
      earnings = ifelse(treat == 1, y1, y0)
    )

  # Calculate true ATT
  att <- mean(data$delta[data$treat == 1])

  # Function to perform matching with/without bias correction
  nn_match <- function(data, vars, bias_vars = NULL) {
    treated <- data[data$treat == 1, ]
    control <- data[data$treat == 0, ]

    # Calculate Mahalanobis distances
    X_treated <- as.matrix(treated[, vars])
    X_control <- as.matrix(control[, vars])
    cov_matrix <- cov(data[, vars])

    distances <- matrix(NA, nrow = nrow(X_treated), ncol = nrow(X_control))
    for (i in 1:nrow(X_treated)) {
      for (j in 1:nrow(X_control)) {
        distances[i, j] <- mahalanobis(
          X_treated[i, ],
          X_control[j, ],
          cov_matrix
        )
      }
    }

    # Find matches
    matches <- apply(distances, 1, which.min)

    # Calculate treatment effects
    te <- treated$earnings - control$earnings[matches]

    if (!is.null(bias_vars)) {
      # Bias correction
      control_matched <- control[matches, ]
      bias_reg <- fixest::feols(
        reformulate(bias_vars, response = "earnings"),
        data = control_matched
      )
      te <- te -
        predict(bias_reg, newdata = treated[, bias_vars]) +
        predict(bias_reg, newdata = control_matched[, bias_vars])
    }

    return(mean(te))
  }

  # Calculate estimates for different specifications
  results <- c(
    att = att,
    # Underfit model
    match1 = nn_match(data, c("age", "gpa")),
    match2 = nn_match(data, c("age", "gpa"), c("age", "gpa")),
    # Correct specification
    match3 = nn_match(data, c("age", "gpa", "age_sq", "gpa_sq", "interaction")),
    match4 = nn_match(
      data,
      c("age", "gpa", "age_sq", "gpa_sq", "interaction"),
      c("age", "gpa", "age_sq", "gpa_sq", "interaction")
    ),
    # Overfit model
    match5 = nn_match(
      data,
      c("age", "gpa", "interaction", "age_sq", "gpa_sq", "age_3", "gpa_3")
    ),
    match6 = nn_match(
      data,
      c("age", "gpa", "interaction", "age_sq", "gpa_sq", "age_3", "gpa_3"),
      c("age", "gpa", "interaction", "age_sq", "gpa_sq", "age_3", "gpa_3")
    )
  )

  return(results)
}

# Run simulation
set.seed(12345)
n_sims <- 1000
results <- replicate(n_sims, match_bc())
results_df <- as.data.frame(t(results))

# Create plots
theme_set(theme_minimal())

# Function to create density plot
create_density_plot <- function(data, vars, title, note) {
  ggplot(data) +
    geom_density(
      aes(x = .data[[vars[1]]], color = "Non-bias-corrected"),
      size = 1
    ) +
    geom_density(
      aes(x = .data[[vars[2]]], color = "Bias-corrected"),
      size = 1
    ) +
    geom_vline(xintercept = mean(data$att), linetype = "dashed") +
    scale_color_manual(values = c("blue", "red")) +
    labs(
      title = title,
      subtitle = note,
      x = "ATT Estimate",
      y = "Density",
      color = "Method"
    ) +
    theme(legend.position = "bottom")
}

# Create individual plots
p1 <- create_density_plot(
  results_df,
  c("match1", "match2"),
  "Underfit Model",
  "Controls for age and gpa only"
)

p2 <- create_density_plot(
  results_df,
  c("match3", "match4"),
  "Correctly Specified Model",
  "Controls for age, gpa, squares, and interaction"
)

p3 <- create_density_plot(
  results_df,
  c("match5", "match6"),
  "Overfit Model",
  "Controls for age, gpa, squares, cubes, and interaction"
)

# Combine plots
gridExtra::grid.arrange(
  p1,
  p2,
  p3,
  ncol = 3,
  top = "Comparison of ATT Estimates Across Model Specifications"
)
