# Financial Statistics Manual example datasets

These `.dta` and `.stbcal` files are example assets referenced by the Stata 19
Financial Statistics Reference Manual entries tested in `tests/r/manual-fin/`.
They are not committed; `helper-manual.R` downloads any missing file on demand
into this gitignored directory.

- Source (datasets): <https://www.stata-press.com/data/r19/fin.html>
  - `finex.dta` (`https://www.stata-press.com/data/r19/finex.dta`)
  - `stocks.dta` (`https://www.stata-press.com/data/r19/stocks.dta`)
- Source (business calendar): <https://www.stata.com/businesscals/r19/files/_stock.stbcal>
- No StataCorp PDF/manual text is stored here; see `AGENTS.md` for the
  clean-room manual policy.
