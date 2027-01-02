# Extracted from https://theeffectbook.net/ch-PartialIdentification.html
# --- R block 1 ---
library(tidyverse); library(sensemakr)
cc <- causaldata::ccdrug

# The . means "include all the variables you haven't
# mentioned yet" which is just custody
m <- lm(custody ~ ., data = cc)

# The full set of covariates, everything but intercept and treatment
all_covs <- m %>% coef() %>% names()
all_covs <- all_covs[3:length(all_covs)]

# Create bounds with strength similar to different covariates
all_bounds <- ovb_bounds(m, treatment = 'male',
                        benchmark_covariates = list(
                          'All Covariates' = all_covs,
                          'Culpability' = all_covs[6:8],
                          'Drug Class' = all_covs[12:16]))

# Make a graph, with a big range for the "All Covariates" adjustment
ovb_contour_plot(m, treatment = 'male', 
                 lim = .3, lim.y = 1)
# And add our adjusted estimates to the plot
add_bound_to_contour(bounds = all_bounds)
# Find the robustness value from the graph
robustness_value(m, 'male')

# Extreme-case analysis
ovb_extreme_plot(m, treatment = 'male')

# --- R block 2 ---
library(rbounds); library(MatchIt); library(tidyverse)
cc <- causaldata::ccdrug

# We are using MatchIt to match, as that's the original way rbounds was 
# designed to work, but anything that makes pairs should work fine.
# use everything but custody to match
m <- matchit(male ~ . - custody,
                 data = cc, replace = TRUE)
# Get the outcomes for each pair, match.matrix contains
# row numbers for the treated and control observations
# Make sure that your rownames() are 1, 2, 3, etc.
treated_rows <- as.numeric(rownames(m$match.matrix))
control_rows <- as.numeric(m$match.matrix)
pairs <- data.frame(Treated = cc$custody[treated_rows],
                    Control = cc$custody[control_rows]) %>%
  # don't include unmatched treated observations
  filter(!is.na(Control))

# For a binary outcome, we count up the number of 
# "discordant pairs" with different outcomes
true_only_treated = sum(pairs$Treated == 1 & pairs$Control == 0)
true_only_control = sum(pairs$Treated == 0 & pairs$Control == 1)

# For our binary outcome. Select which Gammas to evaluate
binarysens(true_only_control, true_only_treated,
           Gamma = 2, GammaInc = .1)

# Pretending we have a continuous outcome
psens(pairs$Treated, pairs$Control, Gamma = 2, GammaInc = .1)

# For continuous outcomes, we can use the sensitivitymw
# package to get a confidence interval for our effect
library(sensitivitymw)
senmwCI(as.matrix(pairs), gamma = 1.6)
