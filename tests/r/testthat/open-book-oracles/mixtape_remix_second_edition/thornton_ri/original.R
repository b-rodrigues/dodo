library(tidyverse)
library(haven)

# Keep respondents with a known treatment assignment.
hiv <- read_dta("https://raw.githubusercontent.com/scunning1975/mixtape/master/thornton_hiv.dta") |>
  filter(!is.na(any))

# Calculate the signed difference in means (SDO), keeping 2,222 treated units.
permuteHIV <- function(df, random = TRUE) {
  tb <- df
  
  if (random == TRUE) {
    # Randomly select exactly 2,222 respondents for treatment
    treatment_indices <- sample(nrow(tb), 2222)
    tb <- tb |>
      mutate(any = if_else(row_number() %in% treatment_indices, 1, 0))
  }
  
  # Calculate mean outcome for treatment and control groups
  te1 <- tb |>
    filter(any == 1) |>
    pull(got) |>
    mean(na.rm = TRUE)
  
  te0 <- tb |>
    filter(any == 0) |>
    pull(got) |>
    mean(na.rm = TRUE)
  
  te1 - te0
}

# Calculate the SDO for the observed assignment.
observed_sdo <- permuteHIV(hiv, random = FALSE)

# Include the observed assignment and 999 random assignments.
iterations <- 1000

# Generate the randomization distribution of signed SDOs.
permutation <- tibble(
  iteration = 1:iterations,
  sdo = c(observed_sdo, map_dbl(2:iterations, ~permuteHIV(hiv, random = TRUE)))
)

# Estimate the upper-tail p-value.
p_value <- mean(permutation$sdo >= observed_sdo)

# Display results
cat("Observed SDO:", observed_sdo, "\n")
cat("Approximate upper-tail p-value:", p_value, "\n")
