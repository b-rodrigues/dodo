# Manual example datasets

These `.dta` files are the example datasets referenced by the Stata 19
Customizable Tables and Collected Results Reference Manual entries tested in
`tests/r/manual-tables/`. They are **not** committed to the repository;
`helper-manual.R` downloads any missing file on demand into this gitignored
directory.

- Source: <https://www.stata-press.com/data/r19/t.html> (Stata Press, Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- They are cached locally only as deterministic fixtures for the documentation
  example tests. The Stata Press page notes that some datasets are fictional and
  that the documentation datasets should not be used for substantive analysis.
- Datasets downloaded on demand: `nhanes2`, `nhanes2l`, `college`. The
  collection-principles examples use the repository's `auto.dta` fixture or
  `sysuse auto`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
