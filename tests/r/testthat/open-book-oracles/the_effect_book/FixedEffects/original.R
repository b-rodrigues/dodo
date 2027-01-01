# Extracted from https://theeffectbook.net/ch-FixedEffects.html
# --- R block 1 ---
library(tidyverse); library(modelsummary)
gm <- causaldata::gapminder

gm <- gm %>%
    # Put GDP per capita in log format since it's very skewed
    mutate(log_GDPperCap = log(gdpPercap)) %>%
    # Perform each calculation by group
    group_by(country) %>%
    # Get within variation by subtracting out the mean
    mutate(lifeExp_within = lifeExp - mean(lifeExp),
    log_GDPperCap_within = log_GDPperCap - mean(log_GDPperCap)) %>%
    # We no longer need the grouping
    ungroup()

# Analyze the within variation
m1 <- lm(lifeExp_within ~ log_GDPperCap_within, data = gm)
msummary(m1, stars = c('*' = .1, '**' = .05, '***' = .01))

# --- R block 2 ---
library(tidyverse); library(modelsummary)
gm <- causaldata::gapminder 

# Simply include a factor variable in the model to get it turned 
# to binary variables. You can use factor() to ensure it's done.
m2 <- lm(lifeExp ~ factor(country) + log(gdpPercap), data = gm)
msummary(m2, stars = c('*' = .1, '**' = .05, '***' = .01))

# --- R block 3 ---
library(tidyverse); library(modelsummary); library(fixest)
gm <- causaldata::gapminder 

# Run our two-way fixed effects model (TWFE).
# First the non-fixed effects part of the model
# Then a |, then the fixed effects we want
twfe <- feols(lifeExp ~ log(gdpPercap) | country + year,
             data = gm)
# Note that old versions of feols clustered by the first 
# fixed effect by default. This no longer happens
msummary(twfe, stars = c('*' = .1, '**' = .05, '***' = .01))

# --- R block 4 ---
library(tidyverse); library(modelsummary); library(fixest)
gm <- causaldata::gapminder 

# use vcov = ~clutervariable to cluster
clfe <- feols(lifeExp ~ log(gdpPercap) | country, data = gm, vcov = ~country)
msummary(clfe, stars = c('*' = .1, '**' = .05, '***' = .01))
