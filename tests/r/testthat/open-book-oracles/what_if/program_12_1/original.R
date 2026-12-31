# Extracted from remlapmot/cibookex-r R companion, Program 12.1
library(here)

# install.packages("readxl") # install package if required
library("readxl")

nhefs <- read_excel(here("data", "NHEFS.xls"))
nhefs$cens <- ifelse(is.na(nhefs$wt82), 1, 0)

# provisionally ignore subjects with missing values for weight in 1982
nhefs.nmv <-
  nhefs[which(!is.na(nhefs$wt82)),]

lm(wt82_71 ~ qsmk, data = nhefs.nmv)
# Smoking cessation
predict(lm(wt82_71 ~ qsmk, data = nhefs.nmv), data.frame(qsmk = 1))
# No smoking cessation
predict(lm(wt82_71 ~ qsmk, data = nhefs.nmv), data.frame(qsmk = 0))

# Table
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 0),]$age)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 0),]$wt71)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 0),]$smokeintensity)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 0),]$smokeyrs)

summary(nhefs.nmv[which(nhefs.nmv$qsmk == 1),]$age)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 1),]$wt71)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 1),]$smokeintensity)
summary(nhefs.nmv[which(nhefs.nmv$qsmk == 1),]$smokeyrs)

table(nhefs.nmv$qsmk, nhefs.nmv$sex)
prop.table(table(nhefs.nmv$qsmk, nhefs.nmv$sex), 1)

table(nhefs.nmv$qsmk, nhefs.nmv$race)
prop.table(table(nhefs.nmv$qsmk, nhefs.nmv$race), 1)

table(nhefs.nmv$qsmk, nhefs.nmv$education)
prop.table(table(nhefs.nmv$qsmk, nhefs.nmv$education), 1)

table(nhefs.nmv$qsmk, nhefs.nmv$exercise)
prop.table(table(nhefs.nmv$qsmk, nhefs.nmv$exercise), 1)

table(nhefs.nmv$qsmk, nhefs.nmv$active)
prop.table(table(nhefs.nmv$qsmk, nhefs.nmv$active), 1)
