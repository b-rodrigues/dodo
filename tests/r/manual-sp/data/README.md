# Spatial Reference Manual example datasets

These `.dta` files and shapefile datasets are referenced by the Stata 19
Spatial Reference Manual entries tested in `tests/r/manual-sp/`. They are not
committed; `helper-manual.R` downloads any missing file on demand into this
gitignored directory.

- Source: <https://www.stata-press.com/data/r19/sp.html> (Stata Press, Stata 19
  documentation datasets; direct files are served from
  `https://www.stata-press.com/data/r19/<filename>`).
- Assets downloaded on demand: `homicide1990.dta`,
  `homicide1990_shp.dta`, `dui_southern.dta`, `dui_southern_shp.dta`,
  `homicide_1960_1990.dta`, `homicide_1960_1990_shp.dta`, `project_cs.dta`,
  `project_panel.dta`, `counties.dta`, `texas_ue.dta`, `exports.dta`.
- No StataCorp PDF/manual text is stored here; see the repository rules in
  `AGENTS.md` for the clean-room manual policy.
