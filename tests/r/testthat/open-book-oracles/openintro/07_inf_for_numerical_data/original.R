# R code extracted from OpenIntroStat_oilabs-tidy/07_inf_for_numerical_data/inf_for_numerical_data.Rmd
knitr::opts_chunk$set(eval = TRUE, results = FALSE, fig.show = "hide", message = FALSE)

library(tidyverse)
library(openintro)
library(infer)
library(skimr)

data(yrbss)

?yrbss

glimpse(yrbss)

yrbss |>
  skim()

yrbss <- yrbss |>
  mutate(physical_3plus = if_else(physically_active_7d > 2, "yes", "no"))

yrbss |>
  group_by(physical_3plus) |>
  summarise(mean_weight = mean(weight, na.rm = TRUE))

obs_diff <- yrbss |>
  select(weight, physical_3plus) |>
  drop_na() |>
  specify(weight ~ physical_3plus) |>
  calculate(stat = "diff in means", order = c("yes", "no"))

null_dist <- yrbss |>
  select(weight, physical_3plus) |>
  drop_na() |>
  specify(weight ~ physical_3plus) |>
  hypothesize(null = "independence") |>
  generate(reps = 1000, type = "permute") |>
  calculate(stat = "diff in means", order = c("yes", "no"))

ggplot(data = null_dist, aes(x = stat)) +
  geom_histogram()

null_dist |>
  get_p_value(obs_stat = obs_diff, direction = "two_sided")
