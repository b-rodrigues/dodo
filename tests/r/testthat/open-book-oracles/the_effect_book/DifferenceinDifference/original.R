# Extracted from https://theeffectbook.net/ch-DifferenceinDifference.html
# --- R block 1 ---
library(tidyverse); library(modelsummary); library(fixest)
od <- causaldata::organ_donations

# Treatment variable
od <- od %>%
     mutate(Treated = State == 'California' & 
            Quarter %in% c('Q32011','Q42011','Q12012'))

# cluster using vcov = ~clustervariable
clfe <- feols(Rate ~ Treated | State + Quarter,
           data = od, vcov = ~State)
msummary(clfe, stars = c('*' = .1, '**' = .05, '***' = .01))

# --- R block 2 ---
library(tidyverse); library(modelsummary); library(fixest)
od <- causaldata::organ_donations %>%
    # Use only pre-treatment data
    filter(Quarter_Num <= 3)

# Create our fake treatment variables
od <- od %>%
    mutate(FakeTreat1 = State == 'California' & 
           Quarter %in% c('Q12011','Q22011'),
           FakeTreat2 = State == 'California' &
           Quarter == 'Q22011')

# Run the same model we did before but with our fake treatment
clfe1 <- feols(Rate ~ FakeTreat1 | State + Quarter,
    data = od, vcov = ~State)
clfe2 <- feols(Rate ~ FakeTreat2 | State + Quarter,
  data = od, vcov = ~State)

msummary(list(clfe1,clfe2), stars = c('*' = .1, '**' = .05, '***' = .01))

# --- R block 3 ---
library(tidyverse); library(fixest)
od <- causaldata::organ_donations

# Treatment variable
od <- od %>% mutate(California = State == 'California')

# Interact quarter with being in the treated group using
# the fixest i() function, which also lets us specify
# a reference period (using the numeric version of Quarter)
clfe <- feols(Rate ~ i(Quarter_Num, California, ref = 3) | 
            State + Quarter_Num, data = od, vcov = ~State)

# And use coefplot() for a graph of effects
coefplot(clfe)
