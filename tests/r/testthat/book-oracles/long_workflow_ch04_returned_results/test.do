* J. Scott Long, The Workflow of Data Analysis Using Stata.
* Companion do-file wf4-returned.do: centering age with returned results.
capture log close
version 10
use wf-lfp, clear
summarize age
generate age_mean = age - 42.53785
summarize age
generate age_meanV2 = age - r(mean)
summarize age
generate double age_meanV3 = age - r(mean)
summarize age_mean age_meanV2 age_meanV3
