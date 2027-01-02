# R code extracted from OpenIntroStat_oilabs-tidy/01_intro_to_r/intro_to_r.Rmd
knitr::opts_chunk$set(eval = TRUE, results = FALSE)
library(tidyverse)
library(openintro)

knitr::include_graphics("img/r-interface-2020.png")

install.packages("tidyverse")
install.packages("openintro")

library(tidyverse)
library(openintro)

arbuthnot

arbuthnot

glimpse(arbuthnot)

glimpse(arbuthnot)

arbuthnot$boys

ggplot(data = arbuthnot, aes(x = year, y = girls)) + 
  geom_point()

ggplot(data = arbuthnot, aes(x = year, y = girls)) +
  geom_line()

?ggplot

5218 + 4683

arbuthnot$boys + arbuthnot$girls

arbuthnot <- arbuthnot |>
  mutate(total = boys + girls)

ggplot(data = arbuthnot, aes(x = year, y = total)) + 
  geom_line()

5218 / 4683

arbuthnot <- arbuthnot |>
  mutate(boy_to_girl_ratio = boys / girls)

5218 / (5218 + 4683)

arbuthnot <- arbuthnot |>
  mutate(boy_ratio = boys / total)

arbuthnot <- arbuthnot |>
  mutate(more_boys = boys > girls)

arbuthnot |>
  summarize(min = min(boys),
            max = max(boys)
            )

present |>
  arrange(desc(total))
