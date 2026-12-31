# %%
library(dplyr)
library(haven)

ri <- read_dta("https://github.com/scunning1975/mixtape/raw/master/ri.dta") |>
  mutate(id = row_number())

# %%
# Create all assignments with four treated units.
combinations <- as.data.frame(t(combn(ri$id, 4)))
names(combinations) <- c("treated1", "treated2", "treated3", "treated4")
combinations$permutation <- seq_len(nrow(combinations))

assignments <- cross_join(combinations, ri) |>
  mutate(d = id == treated1 | id == treated2 | id == treated3 | id == treated4)

# %%
# Calculate the absolute treated–control difference for each assignment.
ate_data <- assignments |>
  summarise(
    .by = permutation,
    te1 = mean(y[d], na.rm = TRUE),
    te0 = mean(y[!d], na.rm = TRUE)
  ) |>
  mutate(statistic = abs(te1 - te0))

# %%
# The observed assignment treats the first four rows (permutation 1).
observed <- ate_data$statistic[ate_data$permutation == 1]
p_value <- mean(ate_data$statistic >= observed)

cat("Observed statistic:", observed, "\n")
cat("Exact two-sided p-value:", p_value, "\n")
