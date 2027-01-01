# Extracted from remlapmot/cibookex-r R companion, Program 16.2
#install.packages ("sem") # install package if required
library(sem)

model1 <- tsls(wt82_71 ~ qsmk, ~ highprice, data = nhefs.iv)
summary(model1)
confint(model1)  # note the wide confidence intervals
