# Choice Models Reference Manual example datasets

These `.dta` files are example datasets referenced by the Stata 19 Choice
Models Reference Manual (`[CM]`) entries tested in `tests/r/manual-cm/`. They
are not committed; `helper-manual.R` downloads any missing file on demand into
this gitignored directory.

- Source: <https://www.stata-press.com/data/r19/> (Stata Press, Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- Datasets downloaded on demand: `carchoice`, `carchoice_errors`,
  `carchoice_missing`, `carchoice_panel`, `evignet`, `inschoice`, `restaurant`,
  `transport`, `transport_unbalanced`, `travel`, `wlsrank`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
