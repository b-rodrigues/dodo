# %%
library(SCtools)


placebos <- generate.placebos(dataprep_out, synth_out, Sigf.ipop = 3)

plot_placebos(
  placebos, discard.extreme = FALSE, xlab = "Year",
  ylab = "Gap in Black male prisoner counts"
)

mspe.plot(placebos, discard.extreme = FALSE, plot.hist = TRUE)
