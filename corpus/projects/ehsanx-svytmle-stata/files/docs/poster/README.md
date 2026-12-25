# Poster: 2026 Canadian Stata Conference

**svytmle: Cross-fitted TMLE and AIPW for complex survey data in Stata**
M. Ehsan Karim, University of British Columbia.
Poster session, 2026 Canadian Stata Conference, University of British Columbia, Vancouver,
5–6 November 2026 ([program and abstract](https://www.stata.com/meeting/canada26/)).

![Poster preview](poster-preview.png)

## Files

| Path | What it is |
|---|---|
| `poster.pdf` | Print-ready poster, 48 × 36 in landscape, one page, vector (built) |
| `poster-preview.png` | 40-dpi preview of the PDF (built) |
| `poster.html`, `poster.css` | Poster source; edit these |
| `build.sh` | HTML → PDF with headless Edge/Chrome: a layout guard, then the PDF, a one-page check and the preview |
| `analysis/poster_analysis.do` | Computes every number and both Stata figures |
| `analysis/poster_numbers.csv` | Every number quoted on the poster (key, value, note) |
| `analysis/poster_jackknife.do` → `poster_jackknife.csv` | Section 1: `svy jackknife _b: teffects ipwra` on NHANES, timed (2–3 hours) |
| `figures/fig_design_se.svg` | Section 5: SE of one estimate under four `svyset` declarations (Stata) |
| `figures/fig_cert.svg` | Section 6: \|Stata − R\| over the certification checks (Stata) |
| `figures/*.png` | Raster copies of the Stata figures, for slides |
| `assets/fig_folds.svg` | Section 3 diagram: row-level vs whole-PSU folds (`tools/make_diagram.py`) |
| `assets/qr-repo.svg` | QR code for the repository URL (`tools/make_qr.py`) |

## Rebuild

```bash
# 1. numbers and Stata figures (about 2 minutes; Stata 15+). Run alone: timings are on the poster.
cd docs/poster/analysis
"C:/Program Files/Stata15/StataSE-64.exe" /e do poster_analysis.do   # or: stata -b do poster_analysis.do
grep "POSTER ANALYSIS DONE" poster_analysis.log                       # batch Stata always exits 0
#    optional, 2-3 hours: the svy jackknife row of the section 1 table
"C:/Program Files/Stata15/StataSE-64.exe" /e do poster_jackknife.do

# 2. diagram and QR code (Python 3; the QR needs: pip install segno)
cd docs/poster
python tools/make_diagram.py
python tools/make_qr.py "https://github.com/ehsanx/svytmle-stata"

# 3. PDF + preview
bash docs/poster/build.sh
```

Notes:

* `poster_analysis.do` needs `cert/fixtures/N1_nhanes_E1.dta`. That NHANES 2007–2018 analytic
  file is built by `cert/make_fixtures.R` and is not shipped. The public `webuse nhanes2`
  example needs internet; without it the script skips those numbers.
* The figures, diagram and poster use the **Source Sans Pro** font, with Consolas for code.
  Install the font, or the browser substitutes a fallback and the layout shifts.
* `build.sh` first loads the page and reads a layout guard (a script at the end of
  `poster.html`). It stops if any column runs into the footer, if a code or output line is
  cut off, or if a placeholder is left unfilled. `FORCE=1 bash build.sh` builds anyway, for
  looking at the problem. Fix an overflow by shortening the text, not by shrinking the fonts.
* The page has no bleed. The navy header runs to the edge, and the footer text is about
  0.35 in from the bottom.
* The QR code and the "Try it" lines point to github.com/ehsanx/svytmle-stata. If the URL
  changes, edit `poster.html` and re-run `tools/make_qr.py`.
* The numbers in `poster.html` are typed in by hand. After re-running the analysis, compare
  them with `poster_numbers.csv` (see the next table).

## Where each number comes from

| Poster | `poster_numbers.csv` key(s) |
|---|---|
| Section 4 output block, tiles: ATE 4.4 pp (2.8 to 5.9), RR 1.12 (1.08 to 1.17) | `e1_ate`, `e1_lb`, `e1_ub`, `e1_rr*`, `e1_or*` |
| 33% short sleep, 37% obesity | `e1_prev_A`, `e1_prev_Y` |
| Section 1 times: `margins` 2.3 s, `teffects ipwra` 28 s, svytmle 1.4 s | `gcomp_secs`, `te_ipwra_secs`, `e1_secs` (machine dependent; run alone) |
| Section 1 jackknife time: 88 min for 184 refits (jackknife SE 0.0081, df 94) | `jk_secs`, `jk_reps` in `poster_jackknife.csv` |
| Section 1: `svy: teffects` r(322); `teffects aipw [pw]` r(101) in Stata 15.1 | `rc_svy_teffects`, `rc_teffects_aipw_pw`; pweights in `teffects aipw` from StataNow 18 per the Stata 18/19 manuals |
| Section 4 note: TMLE 4.36 pp, AIPW 4.35 pp (SE 0.0080); `teffects ipwra` 4.40 pp (SE 0.0089) | `e1_ate`, `e1_se`, `e1_aipw_*`, `te_ipwra_*` |
| Section 4 tile: propensity range 0.15–0.78 | `e1_ps_min`, `e1_ps_max` |
| Section 5: SE 0.0080 / 0.0087 (+9%) / 0.0084 (+4%) / 0.0045 (−43%) | `se_full`, `se_nostrata`, `se_nopsu`, `se_psucode` |
| PSU codes 1–3, so 3 "clusters" | `psu_codes`, `n_psucode` |
| Section 5 caption: z interval 44% too narrow; svy's t(2) interval 23% wider | from `se_psucode`, `se_full`, `e1_df`: 1.96 × 0.004527 vs t(94) × 0.008003 and t(2) × 0.004527 |
| One 2-year cycle: 4,556 adults, 30 PSUs in 15 strata, df 15, CI 8.7% wider than z | `c10_Nsub`, `c10_Npsu`, `c10_Nstrata`, `c10_df`, `c10_wider` |
| Seeds: SD 0.0007 (0.09 SE) | `seeds_sd_ate`, `seeds_sd_in_se` |
| Section 6: 909/909 checks, 855 against R, 627 numeric comparisons, median 7e-16, 90% ≤ 1e-12, max 2.5e-9 (row_eif, case C10) | `cert_*` (the log lists the case and key of the maximum) |
