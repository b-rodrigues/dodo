# Data Management Manual example datasets

These `.dta` files are example datasets referenced by the Stata 19 Data
Management Reference Manual entries tested in `tests/r/manual-data/`. They are
not committed; `helper-manual.R` downloads any missing file on demand into
this gitignored directory.

- Source: <https://www.stata-press.com/data/r19/r.html> (Stata Press Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<name>.dta`).
- Datasets referenced:
  `ages`, `australia10`, `auto2`, `auto4`, `autornd`, `autosize`, `birthdays`, `bpwide`, `census`, `census10`, `census11`, `child`, `college`, `compxmp2`, `countxmpl`, `destring1`, `dupxmpl`, `educ3`, `egenxmpl`, `expandxmpl`, `expclxmpl`, `fillin1`, `fullauto`, `genxmpl1`, `hbp2`, `hbp4`, `hsng`, `ipolxmpl1`, `labelbook1`, `lifeexp`, `nhds2010`, `nlswork`, `recodexmpl`, `renamexmpl`, `reshape1`, `schools`, `sp500`, `stackxmpl`, `states`, `travel`, `xposexmpl`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
