# Load required libraries
library(fixest)
library(ggplot2)
library(rdrobust)
library(rddensity)
library(binsreg)

# Define URL for data
url <- "https://github.com/scunning1975/causal-inference-class/raw/master/hansen_dwi.dta"

# Load the data from github
df <- haven::read_dta(url)

# Round BAC to its recorded precision before comparing it with 0.08.
df$bac1 = round(df$bac1, 3)
df$dui = (df$bac1 >= 0.08)

# 1.b. Re-center our running variable at bac1=0.08
df$bac1_orig = df$bac1
df$bac1 = df$bac1 - 0.08

# Use two separate bandwidths (0.03 to 0.13; 0.055 to 0.105)
# Model: y_i = alpha + delta*DUI_i + alpha1*BAC_i + alpha2*BAC_i*DUI_i + u_i

# First bandwidth
feols(
  c(white, male, acc, aged) ~ dui + bac1 + i(dui, bac1), 
  df[df$bac1_orig >= 0.03 & df$bac1_orig <= 0.13, ], 
  vcov = "hc1"
) |> 
  etable()

# Second bandwidth
feols(
  c(white, male, acc, aged) ~ dui + bac1 + i(dui, bac1), 
  df[df$bac1_orig >= 0.055 & df$bac1_orig <= 0.105, ], 
  vcov = "hc1"
) |> 
  etable()
