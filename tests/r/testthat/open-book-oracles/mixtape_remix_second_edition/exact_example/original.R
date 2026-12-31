# %%
library(MatchIt)
library(ggplot2)
library(haven)
library(dplyr)
library(gridExtra)

# Load the dataset
url <- "https://github.com/scunning1975/mixtape/raw/master/exact_example.dta"
data <- read_dta(url)

# %%
# The ATT weights give each trainee's matched controls equal total weight.
age_match <- matchit(
  treat ~ age,
  data = data,
  method = "exact",
  estimand = "ATT"
)
data_matched <- match.data(age_match)
trainees <- data_matched |> filter(treat == 1)
matched_controls <- data_matched |> filter(treat == 0)
att <- mean(trainees$earnings) -
  weighted.mean(matched_controls$earnings, matched_controls$weights)
sprintf("ATT: %.2f", att)

# %%
hist_treated <- ggplot(trainees, aes(x = age, y = after_stat(density))) +
  geom_histogram(
    binwidth = 2,
    boundary = 18,
    closed = "left",
    fill = "green",
    color = "green",
    alpha = 0.5
  ) +
  labs(title = "Trainees", x = "Age", y = "Density")

# The ATT-weighted density counts a tied age once per trainee.
hist_control <- ggplot(
  matched_controls,
  aes(x = age, y = after_stat(density), weight = weights)
) +
  geom_histogram(
    binwidth = 2,
    boundary = 18,
    closed = "left",
    fill = "blue",
    color = "blue",
    alpha = 0.5
  ) +
  labs(title = "Non-Trainees", x = "Age", y = "Density")

grid.arrange(
  hist_treated,
  hist_control,
  ncol = 2,
  top = "Distribution of Age: Trainees and Matched Sample"
)
