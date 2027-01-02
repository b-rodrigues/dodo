library(fixest)

set.seed(20200403)
n <- 100000L

# Generate the same potential outcomes as in the Perfect Doctor example
y0 <- pmax(rnorm(n, mean = 9.4, sd = 4), 0)
y1 <- pmax(rnorm(n, mean = 10, sd = 4), 0)
delta <- y1 - y0

# Assign vents to the first half of the sample
assigned <- seq_len(n) <= n / 2L
patients <- data.frame(
  y = ifelse(assigned, y1, y0),
  vents = as.integer(assigned)
)

# Calculate average treatment effects and selection bias
ate <- mean(delta)
att <- mean(delta[assigned])
atu <- mean(delta[!assigned])
selection_bias <- mean(y0[assigned]) - mean(y0[!assigned])
share_treated <- mean(assigned)

# Compare the decomposition with the OLS difference in means
sdo <- ate + selection_bias + (1 - share_treated) * (att - atu)
c(ATE = ate, ATT = att, ATU = atu, selection_bias = selection_bias, SDO = sdo)

feols(y ~ vents, data = patients, vcov = "HC1")
