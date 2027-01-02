# %%
library(haven)
library(Synth)

texas <- read_dta("https://raw.github.com/scunning1975/mixtape/master/texas.dta") |>
  as.data.frame()

dataprep_out <- dataprep(
  foo = texas,
  predictors = c("income", "ur", "poverty"),
  predictors.op = "mean",
  time.predictors.prior = 1985:1992,
  special.predictors = list(
    list("bmprison", 1988, "mean"),
    list("bmprison", 1990, "mean"),
    list("bmprison", 1991, "mean"),
    list("bmprison", 1992, "mean"),
    list("alcohol", 1990, "mean"),
    list("aidscapita", 1990, "mean"),
    list("aidscapita", 1991, "mean"),
    list("black", 1990, "mean"),
    list("black", 1991, "mean"),
    list("black", 1992, "mean"),
    list("perc1519", 1990, "mean")),
  dependent = "bmprison",
  unit.variable = "statefip",
  unit.names.variable = "state",
  time.variable = "year",
  treatment.identifier = 48,
  controls.identifier = setdiff(sort(unique(texas$statefip)), 48),
  time.optimize.ssr = 1985:1992,
  time.plot = 1985:2000
)

synth_out <- synth(data.prep.obj = dataprep_out)

path.plot(
  synth_out, dataprep_out, tr.intake = 1993, Xlab = "Year",
  Ylab = "Black male prisoners (count)", Legend = c("Texas", "Synthetic Texas")
)
