# Bayesian Analysis Manual example datasets

These `.dta` files are example datasets referenced by the Stata 19 Bayesian
Analysis Reference Manual entries tested in `tests/r/manual-bayes/`. They are
not committed; `helper-manual.R` downloads any missing file on demand into
this gitignored directory.

- Source: <https://www.stata-press.com/data/r19/r.html> (Stata Press, Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- Datasets downloaded on demand: `oxygen`, `womenwage`, `bmaintro`, `coutput`,
  `lutkepohl2`, `engel1857`, `ships`, `estatus`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
