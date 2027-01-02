# Command spec: Survival data setup, management, and count-time tools (`[ST]` Tier A)

- **Manual references:**
  - `stset`: <https://www.stata.com/manuals/ststset.pdf>
  - `stdescribe` / `stsum` / `stvary` / `stfill` / `stgen`:
    <https://www.stata.com/manuals/ststdescribe.pdf>,
    <https://www.stata.com/manuals/ststsum.pdf>,
    <https://www.stata.com/manuals/ststvary.pdf>,
    <https://www.stata.com/manuals/ststfill.pdf>,
    <https://www.stata.com/manuals/ststgen.pdf>
  - `stsplit` / `stjoin` / `stbase`:
    <https://www.stata.com/manuals/ststsplit.pdf>,
    <https://www.stata.com/manuals/ststbase.pdf>
  - `sttocc` / `sttoct` / `ctset` / `cttost` / `snapspan` / `st_is`:
    <https://www.stata.com/manuals/ststtocc.pdf>,
    <https://www.stata.com/manuals/ststtoct.pdf>,
    <https://www.stata.com/manuals/stctset.pdf>,
    <https://www.stata.com/manuals/stcttost.pdf>,
    <https://www.stata.com/manuals/stsnapspan.pdf>,
    <https://www.stata.com/manuals/stst_is.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`stdescribe`, `stsum`, `stvary`), `n-class` (data declarations & transforms)

## Summary

- `stset` / `streset` / `st` declare and display survival-time metadata via native Stata `_dta[st_*]` dataset characteristics (`st_ver`, `st_t`, `st_d`, `st_bt`, `st_bd`, `st_bt0`, `st_id`, `st_o`, `st_exit`, `st_bs`, `st_wt`, `st_wv`, `st_show`) and generate compact `_st`, `_d`, `_t`, `_t0` (and `_origin` when `origin()` is supplied). Supports `id()`, `failure(var[==numlist])`, `origin()`, `enter()`, `exit(time .|...)`, `time0()`, `scale()`, `if()`, `[fw|iw|pw]`, `noshow`, `clear`, and duplicate-instant probable-error exclusion.
- `stdescribe` summarizes subjects, records, entry/exit times, distinct subjects with gaps, gap durations, time at risk, and failures, storing `r(N_sub)`, `r(N_total)`, `r(N_min..max)`, `r(t0_min..max)`, `r(t1_min..max)`, `r(N_gap)`, `r(gap)`, `r(gap_min..max)`, `r(tr)`, `r(tr_min..max)`, `r(N_fail)`, and `r(f_min..max)`.
- `stsum` computes time at risk, incidence rate, subjects, and exact weighted Kaplan–Meier quartiles (`p25`, `p50`, `p75`), overall and `by()`.
- `stvary` audits subject-level constancy and missingness (`r(cons)`, `r(varies)`, `r(never)`, `r(always)`, `r(miss)`).
- `stfill` carries values forward (`forward`) or populates earliest nonmissing values (`baseline`) chronologically within subject `id()`.
- `stgen` creates subject-history variables (`ever`, `never`, `always`, `min`, `max`, `when`, `when0`, `count`, `count0`, `nfailures`, `ngaps`, `gaplen`, `hasgap`, `minage`, `maxage`).
- `stsplit` splits episodes on `at(numlist)`, `at(failures)`, or `every(#)`, with `after(time=...)` shifting relative to `_origin` and `scale()`, `trim` lower/upper censoring with counts, and updates base time/failure variables on intermediate rows. `stjoin` merges contiguous censored records with identical covariates. `stbase` collapses multiple-record histories to baseline or `at(#)` records.
- `ctset`, `ct`, `cttost`, `sttoct` use native Stata `_dta[ct_*]` characteristics (`ct_t`, `ct_d`, `ct_c`, `ct_e`, `ct_by`) to convert between aggregate count-time and frequency-weighted survival-time tables.
- `snapspan` converts snapshot observations into `(time0, time]` time-span records.
- `st_is`, `st_show`, and `st_ct` validate survival/count-time declarations, returning `r(119)` when absent.
- `sttocc` generates matched nested case-control sets (`_case`, `_set`, `_time`) using `match()`, `n(#)`, and risk-set sampling with the interpreter's deterministic MT19937-64 RNG, sorted by `_set _case`.
