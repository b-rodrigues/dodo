# Load necessary libraries
library(tidyverse)

# Data-generating process (DGP)
set.seed(123)
tb <- tibble(
  female = ifelse(runif(10000) >= 0.5, 1, 0),
  ability = rnorm(10000),
  discrimination = female, # Discrimination linked to being female
  occupation = 1 + 2 * ability - 2 * discrimination + rnorm(10000),
  wage = 1 - discrimination + occupation + 2 * ability + rnorm(10000)
)

# Regressions
lm_1 <- fixest::feols(wage ~ female, tb) # Unconditional, biased
lm_2 <- fixest::feols(wage ~ female + occupation, tb) # Conditional, still biased
lm_3 <- fixest::feols(wage ~ female + occupation + ability, tb) # Fully conditional, unbiased

# Display regression results
fixest::etable(
  lm_1,
  lm_2,
  lm_3,
  headers = c(
    "Unconditional (Biased)",
    "Conditional (Biased)",
    "Fully Conditional (Unbiased)"
  )
)
