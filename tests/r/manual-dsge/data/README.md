# DSGE Manual example datasets

These `.dta` files are example datasets referenced by the Stata 19 Dynamic
Stochastic General Equilibrium Models Reference Manual entries tested in
`tests/r/manual-dsge/`. They are not committed; `helper-manual.R` downloads any
missing file on demand into this gitignored directory.

- Source: <https://www.stata-press.com/data/r19/dsge.html> (Stata Press, Stata
  19 documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- Datasets downloaded on demand: `rates2.dta`, `usmacro2.dta`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
