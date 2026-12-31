# %%
# Create indicators
df$married_women <- ifelse(df$worker == 2, 1, 0)
df$treated3 <- ifelse(df$experimental == 1 & df$married_women == 1, 1, 0)

# Triple diff event study regression
# Omit 2014 from the year indicators and their interactions.
fixest::feols(
  earnings ~ experimental *
    married_women +
    i(year, ref = 2014) +
    i(year, experimental, ref = 2014) +
    i(year, married_women, ref = 2014) +
    i(year, treated3, ref = 2014),
  data = df,
  vcov = ~state
)
