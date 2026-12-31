# R code extracted from OpenIntroStat_oilabs-tidy/04_normal_distribution/normal_distribution.Rmd
knitr::opts_chunk$set(eval = TRUE, results = FALSE, fig.show = "hide", message = FALSE)

library(tidyverse)
library(openintro)

library(tidyverse)
library(openintro)
head(fastfood)

mcdonalds <- fastfood |>
  filter(restaurant == "Mcdonalds")
dairy_queen <- fastfood |>
  filter(restaurant == "Dairy Queen")

dqmean <- mean(dairy_queen$cal_fat)
dqsd <- sd(dairy_queen$cal_fat)

ggplot(data = dairy_queen, aes(x = cal_fat)) +
  geom_blank() +
  geom_histogram(aes(y = ..density..)) +
  stat_function(fun = dnorm, args = c(mean = dqmean, sd = dqsd), col = "tomato")

ggplot(data = dairy_queen, aes(sample = cal_fat)) +
  geom_line(stat = "qq")

sim_norm <- rnorm(n = nrow(dairy_queen), mean = dqmean, sd = dqsd)

qqnormsim(sample = cal_fat, data = dairy_queen)

1 - pnorm(q = 600, mean = dqmean, sd = dqsd)

dairy_queen |>
  filter(cal_fat > 600) |>
  summarise(percent = n() / nrow(dairy_queen))
