# %%
set.seed(10501)
n_obs <- 10000L
n_reps <- 1000L
strategies <- c(
  "No controls",
  "x3",
  "x2 + x3",
  "x1 + x3",
  "x1 + x2",
  "x1 + x2 + x3"
)

simulate_estimates <- function(n_obs) {
  x1 <- rnorm(n_obs, mean = 35, sd = 10)
  x1 <- x1 - mean(x1)
  x2 <- rnorm(n_obs, mean = 35, sd = 10)
  x2 <- x2 - mean(x2)
  x3 <- 10 * x1 + 10 * x2 + rnorm(n_obs, mean = 35, sd = 10)
  x3 <- x3 - mean(x3)

  prob <- 0.5 + 0.25 * (x3 > 0)
  treat <- as.integer(runif(n_obs) < prob)
  y0 <- 100 + 100 * x1 - 50 * x2 + rnorm(n_obs, sd = 5)
  earnings <- y0 + 1000 * treat
  sample <- data.frame(earnings, treat, x1, x2, x3)

  models <- fixest::feols(
    earnings ~ treat + sw0(x3, x2 + x3, x1 + x3, x1 + x2, x1 + x2 + x3),
    data = sample,
    nthreads = 1
  )
  coef(models)[["treat"]]
}

# Monte Carlo summaries ----
# %%
estimates <- replicate(n_reps, simulate_estimates(n_obs))
data.frame(
  strategy = strategies,
  mean_estimate = rowMeans(estimates),
  standard_deviation = apply(estimates, 1, sd)
)
