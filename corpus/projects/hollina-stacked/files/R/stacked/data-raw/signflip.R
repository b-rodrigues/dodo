# signflip: deterministic sign-flip teaching example
#
# Mirrors the "Sign flip" preset of the interactive shiny app in miniature:
# a small early cohort with a large negative effect and three post periods,
# a large late cohort with a positive effect and two post periods, plus
# never-treated units. No noise, so every number in the worked example
# (help pages, Stata sthlp) is exact:
#   expected (treated-unit-weighted) ATT = (2*(-20) + 8*8) / 10 = +2.4
#   naive unweighted stacked TWFE       = -2.769  (wrong sign)
#   stacked Q-weighted estimate        = +2.4    (exact, flat pre-trends)
library(data.table)

units <- data.table(
  id = 1:12,
  group = c(rep("early", 2), rep("late", 8), rep("never", 2)),
  adopt_year = c(rep(4L, 2), rep(5L, 8), rep(NA_integer_, 2)),
  base = c(rep(10, 2), rep(5, 8), rep(8, 2))
)

signflip <- units[, .(year = 1:6), by = .(id, group, adopt_year, base)]
signflip[, effect := 0]
signflip[group == "early" & year >= adopt_year, effect := -20]
signflip[group == "late" & year >= adopt_year, effect := 8]
signflip[, outcome := base + effect]
signflip[, c("base", "effect") := NULL]
data.table::setcolorder(signflip, c("id", "group", "adopt_year", "year", "outcome"))

save(signflip, file = "data/signflip.rda", compress = "bzip2", version = 2)
