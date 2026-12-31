# Extracted from https://theeffectbook.net/ch-Simulation.html
# --- R block 1 ---
library(tidyverse)

# If we want the random data to be the same every time, set a seed
set.seed(1000)

# tibble() creates a tibble; it's like a data.frame
# We must pick a number of observations, here 200
d <- tibble(eps = rnorm(200), # by default mean 0, sd 1
    Y = runif(200), # by default from 0 to 1
    X = sample(0:1, # sample from values 0 and 1
               200, # get 200 observations
               replace = TRUE, # sample with replacement
               prob = c(.8, .2))) # Be 1 20% of the time

# --- R block 2 ---
library(tidyverse)

# If we want the random data to be the same every time, set a seed
set.seed(1000)

# tibble() creates a tibble; it's like a data.frame
# We must pick a number of observations, here 200
d <- tibble(W = runif(200, 0, .1)) %>% # only go from 0 to .1
    mutate(X = runif(200) < .2 + W) %>%
    mutate(Y = 3*X + W + rnorm(200)) # True effect of X on Y is 3

# --- R block 3 ---
library(tidyverse)

# Make sure the seed goes OUTSIDE the function. It makes the random 
# data the same every time, but we want DIFFERENT results each time 
# we run it (but the same set of different results, thus the seed)
set.seed(1000)

# Make a function with the function() function. The "N = 200" argument 
# gives it an argument N that we'll use for sample size. The "=200" sets
# the default sample size to 200
create_data <- function(N = 200) {
    d <- tibble(W = runif(N, 0, .1)) %>%
    mutate(X = runif(N) < .2 + W) %>%
    mutate(Y = 3*X + W + rnorm(N)) 
    
    # Use return() to send our created data back
    return(d)
}

# Run our function!
create_data(500)

# --- R block 4 ---
library(tidyverse)
set.seed(1000)

# N for number of individuals, T for time periods
create_panel_data <- function(N = 200, T = 10) {
    # Create individual IDs with the crossing()
    # function, which makes every combination of two vectors
    # (if you want some to be incomplete, drop them later)
    panel_data <- crossing(ID = 1:N, t = 1:T) %>%
    # And individual/time-varying data
    # (n() means "the number of rows in this data"):
    mutate(W1 = runif(n(), 0, .1))
    
    # Now an individual-specific characteristic
    indiv_data <- tibble(ID = 1:N,
                   W2 = rnorm(N))

    # Join them
    panel_data <- panel_data %>%
        full_join(indiv_data, by = 'ID') %>%
        # Create X, caused by W1 and W2
        mutate(X = 2*W1 + 1.5*W2 + rnorm(n())) %>% 
        # And create Y. The true effect of X on Y is 3
        # But W1 and W2 have causal effects too
        mutate(Y = 3*X + W1 - 2*W2 + rnorm(n()))
    
    return(panel_data)
}

create_panel_data(100, 5)

# --- R block 5 ---
library(tidyverse)
set.seed(1000)

create_het_data <- function(N = 200) {
    d <- tibble(X = runif(N)) %>%
    # Let the standard deviation of the error
    # Be related to X. Heteroskedasticity!
    mutate(Y = 3*X + rnorm(N, sd = X*5)) 
    
    return(d)
}

create_het_data(500)

# --- R block 6 ---
library(tidyverse)
set.seed(1000)

# N for number of individuals, T for time periods
create_clus_data <- function(N = 200, T = 10) {
    # We're going to create errors clustered at the 
    # ID level. So we can follow our steps from making panel data
    panel_data <- crossing(ID = 1:N, t = 1:T) %>%
        # Individual/time-varying data
        mutate(W = runif(n(), 0, .1))
    
    # Now an individual-specific error cluster
    indiv_data <- tibble(ID = 1:N,
                         C = rnorm(N))
    
    # Join them
    panel_data <- panel_data %>%
        full_join(indiv_data, by = 'ID') %>%
        # Create X, caused by W1 and W2
        mutate(X = 2*W + rnorm(n())) %>% 
        # The error term has two components: the individual 
        # cluster C, and the individual-and-time-varying element
        mutate(Y = 3*X + (C + rnorm(n())))
    
    return(panel_data)
}

create_clus_data(100,5)

# --- R block 7 ---
library(tidyverse)
set.seed(1000)

# A function for estimation
est_model <- function(N, T) {
    # Get our data. This uses create_clus_data from earlier
    d <- create_clus_data(N, T)
    
    # Run a model that should be unbiased
    # if clustered errors themselves don't bias us!
    m <- lm(Y ~ X + W, data = d)
    
    # Get the efficient on X, which SHOULD be true value 3 on average
    x_coef <- coef(m)['X']
    
    return(x_coef)
}

# Run our model
est_model(200, 5)

# --- R block 8 ---
library(tidyverse)
library(purrr)
set.seed(1000)

# Estimate our model 1000 times (from 1 to 1000)
estimates <- 1:1000 %>%
    # Run the est_model function each time
    map_dbl(function(x) est_model(N = 200, T = 5))
# There are many map functions in purrr. Since est_model outputs a 
# number (a "double"), we can use map_dbl and get a vector of estimates

# --- R block 9 ---
library(tidyverse); library(purrr); library(broom)
set.seed(1000)

# Data creation function. Let's make the function more flexible
# so we can choose our own true effect!
create_data <- function(N, true) {
    d <- tibble(X = rnorm(N)) %>%
    mutate(Y = true*X + rnorm(n())) 
    
    return(d)
}

# Estimation function. keep is the portion of data in each tail 
# to keep. So .2 would keep the bottom and top 20% of X
est_model <- function(N, keep, true) {
    d <- create_data(N, true)
    
    # Agus' estimator!
    m <- lm(Y~X, data = d %>%
       filter(X <= quantile(X, keep) | X >= quantile(X, (1-keep))))
    
    # Return coefficient and standard error as two elements of a list
    ret <- tidy(m)
    return(list('coef' = ret$estimate[2],
    'se' = ret$std.error[2]))
}

# Run 1000 simulations. use map_df to stack all the results
# together in a data frame
results <- 1:1000 %>%
    map_df(function(x) est_model(N = 1000, 
                                 keep = .2, 
                                 true = 2))
mean(results$coef); sd(results$coef); mean(results$se)

# --- R block 10 ---
library(tidyverse); library(purrr); 
library(broom); library(vtable)
set.seed(1000)

# Estimation function. keep is the portion of data in each tail 
# to keep. So .2 would keep the bottom and top 20% of X
est_model <- function(N, keep, true) {
    d <- create_data(N, true)
    
    # Regular estimator!
    m1 <- lm(Y~X, data = d)
    
    # Agus' estimator!
    m2 <- lm(Y~X, data = d %>%
        filter(X <= quantile(X, keep) | X >= quantile(X, (1-keep))))
    
    # Return coefficients as a list
    return(list('coef_reg' = coef(m1)[2],
    'coef_agus' = coef(m2)[2]))
}

# Run 1000 simulations. Use map_df to stack all the 
# results together in a data frame
results <- 1:1000 %>%
    map_df(function(x) est_model(N = 1000, 
                                keep = .2, true = 2))
sumtable(results)

# --- R block 11 ---
library(tidyverse); library(purrr)
set.seed(1000)

# Have settings for strength of W -> X and for W -> Y
# These are relative to the standard deviation
# of the random components of X and Y, which are 1 each
# (rnorm() defaults to a standard deviation of 1)
create_data <- function(N, effectWX, effectWY) {
    d <- tibble(W = rnorm(N)) %>%
        mutate(X = effectWX*W + rnorm(N)) %>%
        # True effect is 5
        mutate(Y = 5*X + effectWY*W + rnorm(N))
    
    return(d)
}

# Our estimation function
est_model <- function(N, effectWX, effectWY) {
    d <- create_data(N, effectWX, effectWY)
    
    # Biased estimator - no W control!
    # But how bad is it?
    m <- lm(Y~X, data = d)
    
    return(coef(m)['X'])
}

# Iteration function! We'll add an option iters for number of iterations
iterate <- function(N, effectWX, effectWY, iters) {
    results <-  1:iters %>%
        map_dbl(function(x) {
            # Let's add something that lets us keep track
            # of how much progress we've made. Print every 100th iteration
            if (x %% 100 == 0) {print(x)}
            
            # Run our model and return the result
            return(est_model(N, effectWX, effectWY))
        })
    
    # We want to know *how biased* it is, so compare to true-effect 5
    return(mean(results) - 5)
}

# Now try different settings to see how bias changes!
# Here we'll use a small number of iterations (200) to 
# speed things up, but in general bigger is better
iterate(2000, 0, 0, 200) # Should be unbiased
iterate(2000, 0, 1, 200) # Should still be unbiased
iterate(2000, 1, 1, 200) # How much bias? 
iterate(2000, .1, .1, 200) # Now?
# Does it make a difference whether the effect
# is stronger on X or Y?
iterate(2000, .5, .1, 200)
iterate(2000, .1, .5, 200)

# --- R block 12 ---
library(tidyverse); library(purrr); library(broom)
set.seed(1000)

# Follow the description in the text for data creation. Since we want 
# to get minimum sample size and minimum detectable effect, allow both
# sample size and effect to vary.
# diff is the difference in effects between boys and girls
create_data <- function(N, effect, diff) {
    d <- tibble(W = rnorm(N),
        girl = sample(0:1, N, replace = TRUE)) %>%
        # A one-SD change in W makes treatment 10% less likely
        mutate(Training = runif(N) + .1*W < .5) %>%
        mutate(Test = effect*Training + diff*girl*Training + 
                      4*W + rnorm(N, sd = 9))
    
    return(d)
}

# Our estimation function
est_model <- function(N, effect, diff) {
    d <- create_data(N, effect, diff)
    
    # Our model
    m <- lm(Test~girl*Training + W, data = d)
    tidied <- tidy(m)
    
    # By looking we can spot that the interaction
    # term is in the 5th row
    sig <- tidied$p.value[5] < .05
    
    return(sig)
}

# Iteration function!
iterate <- function(N, effect, diff, iters) {
    results <-  1:iters %>%
    map_dbl(function(x) {
        # To keep track of progress
        if (x %% 100 == 0) {print(x)}
        
        # Run our model and return the result
        return(est_model(N, effect, diff))
    })
    
    # We want to know statistical power, 
    # i.e., the proportion of significant results
    return(mean(results))
}

# Let's find the minimum sample size
mss <- tibble(N = c(10000, 15000, 20000, 25000))
mss$power <- c(10000, 15000, 20000, 25000) %>%
    # Before we had to do function(x) here, but now the argument we're 
    # passing is the first argument of iterate() so we don't need it
    map_dbl(iterate, effect = 2, diff = .8, iter = 500)
# Look for the first N with power above 90%
mss

# Now for the minimum detectable effect
mde <- tibble(effect = c(.8, 1.6, 2.4, 3.2))
mde$power <-  c(.8, 1.6, 2.4, 3.2) %>%
    map_dbl(function(x) iterate(N = 2000, effect = 2,
      diff = x, iter = 500))
# Look for the first effect wth power above 90%
mde

# --- R block 13 ---
library(tidyverse)

# Get our data set
data(mtcars)

# Resampling function
create_boot <- function(d) {
    d <- d %>%
            slice_sample(n = nrow(d), replace = TRUE)
    return(d)
    
    # Or more "by-hand"
    # index <- sample(1:nrow(d), nrow(d), replace = TRUE)
    # d <- d[index,]
}

# Get a bootstrap sample
create_boot(mtcars)

# --- R block 14 ---
library(tidyverse); library(boot)
set.seed(1000)

# Get our data set
data(mtcars)

# Our estimation function. The first argument must be the data
# and the second the indices defining the bootstrap sample
est_model <- function(d, index) {
    # Run our model
    # Use index to pick the bootstrap sample
    m <- lm(hp ~ mpg + wt, data = d[index,])
    
    # Return the estimate(s) we want to bootstrap
    return(c(coef(m)['mpg'],
             coef(m)['wt']))
}

# Now the bootstrap call!
results <- boot(mtcars, # data
                est_model, # Estimation function,
                1000) # Number of bootstrap simulations

# See the coefficient estimates and their bootstrap standard errors
results

# --- R block 15 ---
library(tidyverse)
set.seed(1000)

# Example data
d <- tibble(ID = c(1,1,2,2,3,3),
            X = 1:6)
# Now, get our data set just of IDs
IDs <- tibble(ID = unique(d$ID))

# Our bootstrap resampling function
create_boot <- function(d, IDs) {
    # Resample our ID data
    bs_ID <- IDs %>%
            sample_n(size = n(), replace = TRUE)
    
    # And our full data
    bs_d <- d %>%
            inner_join(bs_ID, by = 'ID',
               relationship = 'many-to-many')
    return(bs_d)
}

# Create a cluster bootstrap data set
create_boot(d, IDs)
