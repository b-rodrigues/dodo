# Script to prepare the smoke example dataset
# This data contains county-level smoke plume and PM2.5 measurements for 2016

library(data.table)

# Read the raw data
raw_data <- fread("../../stacked-did-example/data/smoke.csv")

# Create the smoke dataset for the package
smoke <- data.table(
  fips = raw_data$fips,
  date = as.Date(raw_data$date),
  first_smoke_day = as.Date(raw_data$first_smoke_day),
  dietal_pm25 = raw_data$dietal_pm25
)

# Save as .rda file
save(smoke, file = "data/smoke.rda", compress = "bzip2")
