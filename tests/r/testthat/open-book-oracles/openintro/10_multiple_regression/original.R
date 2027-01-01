# R code extracted from OpenIntroStat_oilabs-tidy/09_multiple_regression/multiple_regression.Rmd
knitr::opts_chunk$set(eval = TRUE, results = FALSE, fig.show = "hide", message = FALSE)

library(tidyverse)
library(openintro)
library(GGally)
library(broom)

glimpse(evals)

?evals

ggplot(data = evals, aes(x = bty_avg, y = score)) +
  geom_point()

ggplot(data = evals, aes(x = bty_avg, y = score)) +
  geom_jitter()

ggplot(data = evals, aes(x = bty_avg, y = score)) +
  geom_jitter() +
  geom_smooth(method = "lm")

ggplot(data = evals, aes(x = bty_avg, y = score)) +
  geom_jitter() +
  geom_smooth(method = "lm", se = FALSE)

ggplot(data = evals, aes(x = bty_f1lower, y = bty_avg)) +
  geom_point()

evals |>
  summarise(cor(bty_avg, bty_f1lower))

evals |>
  select(contains("bty")) |>
  ggpairs()

m_bty_gen <- lm(score ~ bty_avg + gender, data = evals)
tidy(m_bty_gen)

m_full <- lm(score ~ rank + gender + ethnicity + language + age + cls_perc_eval 
             + cls_students + cls_level + cls_profs + cls_credits + bty_avg, data = evals)
tidy(m_full)
