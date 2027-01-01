# R code extracted from OpenIntroStat_oilabs-tidy/06_inf_for_categorical_data/inf_for_categorical_data.Rmd
knitr::opts_chunk$set(eval = TRUE, results = FALSE, fig.show = "hide", message = FALSE)
library(ggplot2)

library(tidyverse)
library(openintro)
library(infer)

no_helmet <- yrbss |>
  filter(helmet_12m == "never")

no_helmet <- no_helmet |>
  mutate(text_ind = ifelse(text_while_driving_30d == "30", "yes", "no"))

no_helmet |>
  select(text_ind) |>
  drop_na() |>
  specify(response = text_ind, success = "yes") |>
  generate(reps = 1000, type = "bootstrap") |>
  calculate(stat = "prop") |>
  get_ci(level = 0.95)

n <- 1000

p <- seq(from = 0, to = 1, by = 0.01)
me <- 2 * sqrt(p * (1 - p)/n)

dd <- data.frame(p = p, me = me)
ggplot(data = dd, aes(x = p, y = me)) + 
  geom_line() +
  labs(x = "Population Proportion", y = "Margin of Error")

inputPanel(
  numericInput("n", label = "Sample size:", value = 300),
  
  sliderInput("p", label = "Population proportion:",
              min = 0, max = 1, value = 0.1, step = 0.01),
  
  numericInput("x_min", label = "Min for x-axis:", value = 0, min = 0, max = 1),
  numericInput("x_max", label = "Max for x-axis:", value = 1, min = 0, max = 1)
)

renderPlot({
  pp <- data.frame(p_hat = rep(0, 5000))
  for(i in 1:5000){
    samp <- sample(c(TRUE, FALSE), input$n, replace = TRUE, 
                   prob = c(input$p, 1 - input$p))
    pp$p_hat[i] <- sum(samp == TRUE) / input$n
  }
  bw <- diff(range(pp$p_hat)) / 30
  ggplot(data = pp, aes(x = p_hat)) +
    geom_histogram(binwidth = bw) +
    xlim(input$x_min, input$x_max) +
    ggtitle(paste0("Distribution of p_hats, drawn from p = ", input$p, ", n = ", input$n))
})
