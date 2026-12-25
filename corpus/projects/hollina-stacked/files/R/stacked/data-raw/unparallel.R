# unparallel: deterministic non-parallel-trends teaching example
#
# Mirrors the "Unparallel trends" preset of the interactive shiny app in
# miniature: staggered treated cohorts that drift on a differential linear
# trend relative to the never-treated controls, so the parallel-trends
# assumption is violated *before* anyone is treated. No noise, so every
# number in the worked example is exact.
#
# Design (deterministic, no noise):
#   * 12 units observed over years 1-10.
#   * early (4 units): adopt year 5, group slope +2/yr, true effect +10
#   * late  (4 units): adopt year 7, group slope +2/yr, true effect +10
#   * never (4 units): never adopt,  group slope  0/yr
#   * outcome = base + slope*(year-1) + (effect if year >= adopt_year)
#
# Because the treated cohorts trend up 2 units/yr faster than the controls
# in *every* period, an event-study drawn around adoption shows non-flat
# PRE-period coefficients (they fall by 2 for each year further before
# treatment). The true treatment effect is a clean +10, but a naive DiD that
# ignores the differential trend over-attributes the accumulated drift to
# treatment. The non-zero pre-trends are the teachable diagnostic: when they
# are present, the post-period estimate cannot be read as the causal effect.
library(data.table)

units <- data.table(
  id         = 1:12,
  group      = c(rep("early", 4), rep("late", 4), rep("never", 4)),
  adopt_year = c(rep(5L, 4),      rep(7L, 4),      rep(NA_integer_, 4)),
  base       = 10,
  slope      = c(rep(2, 4),       rep(2, 4),       rep(0, 4))
)

unparallel <- units[, .(year = 1:10), by = .(id, group, adopt_year, base, slope)]
unparallel[, trend := slope * (year - 1)]
unparallel[, effect := 0]
unparallel[!is.na(adopt_year) & year >= adopt_year, effect := 10]
unparallel[, outcome := base + trend + effect]
unparallel[, c("base", "slope", "trend", "effect") := NULL]
data.table::setcolorder(unparallel, c("id", "group", "adopt_year", "year", "outcome"))

save(unparallel, file = "data/unparallel.rda", compress = "bzip2", version = 2)

# Mirror to the Stata package so both ship the same teaching dataset.
stata_data <- "../stacked_did_package_stata/data/unparallel.dta"
if (dir.exists(dirname(stata_data))) {
  haven::write_dta(as.data.frame(unparallel), stata_data)
}
