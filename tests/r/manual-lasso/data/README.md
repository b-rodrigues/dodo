# Lasso Reference Manual example datasets and scripts

These `.dta` datasets and helper `.do` files are referenced by the Stata 19
Lasso Reference Manual entries tested in `tests/r/manual-lasso/`. They are not
committed; `helper-manual.R` downloads any missing file on demand into this
gitignored directory.

- Source: <https://www.stata-press.com/data/r19/r.html> (Stata Press, Stata 19
  documentation datasets and helper scripts; direct files are served from
  `https://www.stata-press.com/data/r19/<filename>`).
- Assets downloaded on demand: `breathe.dta`, `fakesurvey.dta`,
  `fakesurvey_vl.dta`, `fakesurvey2_vl.dta`, `lassoex.dta`, `lungcancer.dta`,
  `newlungcancer.dta`, `mroz.dta`, `mroz2.dta`, `no2.do` (plus built-in
  `sysuse auto`).
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
