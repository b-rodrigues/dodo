# Script to prepare the medicaid example dataset
# This data comes from the American Community Survey (ACS) via IPUMS

library(data.table)

# Read the raw data
raw_data <- fread("../../stacked-did-example/data/acs1860_unins_2008_2021.csv")

# Create the medicaid dataset for the package
medicaid <- data.table(
  state = raw_data$st,
  statefip = raw_data$statefip,
  year = raw_data$year,
  adopt_year = raw_data$adopt_year,
  uninsured = raw_data$unins
)

# Save as .rda file
usethis::use_data(medicaid, overwrite = TRUE)
