# Implemented Stata Commands and Language Features

This document catalogs the Stata commands, Mata features, expressions, and
runtime capabilities currently implemented in **Dodo** (targeting **Stata 19**
by default via `--stata-version 19`).

Each entry includes either a concise inline usage example or, where a full
workflow is more practical, a link to a script in `corpus/projects/` or a test
suite in `tests/r/testthat/` that exercises it end-to-end. For planned work and
known gaps, see [roadmap.md](roadmap.md). For clean-room command specifications,
see `docs/specs/`.

---

## 1. Data I/O, Files, Frames, and Memory

| Command | Supported forms, options & notes | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `use` (`u`, `us`) | `use [varlist] [if] [in] [using] file [, clear nolabel]`; auto-appends `.dta`; restores `_dta[_TStvar]`/`_dta[_TSpanel]` metadata; guards unsaved memory unless `, clear` | `use "data.dta" if age >= 18, clear` | — |
| `sysuse` / `webuse` | Loads bundled/local/adopath `.dta` datasets (`[, clear]`) | `sysuse auto, clear` | — |
| `save` (`sa`, `sav`) | `save file [, replace emptyok orphans]`; atomic temp-file + `sync_all()` + rename; preserves `.dta` metadata, characteristics, value labels, extended missings (`.a`–`.z`), and `strL` variables up to 2045 bytes | `save "cleaned.dta", replace` | — |
| `import delimited` / `insheet` | RFC-4180 CSV/TSV reader (`clear`, `delimiters()`, `varnames()`, `rowrange()`, `colrange()`, `stringcols()`, `numericcols()`, `bindquote(strict\|loose)`, `encoding(utf-8\|latin1\|windows-1252)`, `case(preserve)`, ragged-row max-width, embedded CRLF); `insheet using file [, comma tab names clear]` | `import delimited "sales.csv", varnames(1) clear` | [delimited-io.md](specs/delimited-io.md) |
| `export delimited` / `outsheet` | RFC-4180 CSV/TSV writer (`replace`, `delimiter()`, `novarnames`); legacy `outsheet` | `export delimited using "out.csv", replace` | [delimited-io.md](specs/delimited-io.md) |
| `import excel` / `export excel` | `.xlsx`/`.xls`/`.ods` reader (`sheet()`, `cellrange()`, `firstrow`, `clear`, `describe` returning `r(N_worksheet)`/`r(worksheet_#)`/`r(range_#)`, Excel serial/ISO DateTime to `%td`/`%tc` conversion); multi-sheet writer (`sheetreplace`, `sheetmodify`, `cell()`, `firstrow(variables)`) | [turkiye_phillips_analysis.do](../corpus/projects/atacankck-turkiye-macro-econometrics/files/phillips-curve/scripts/turkiye_phillips_analysis.do) | — |
| `putexcel` | `putexcel set file [, sheet() replace modify]`, cell & `matrix(name)` assignments (`bold`, `italic`), `save`, `close`, `clear`, `describe` | `putexcel set "tbl.xlsx", replace` / `putexcel A1 = matrix(M)` | — |
| `infile` / `outfile` | Free-format, inline-dictionary, and external `.dct` fixed/free readers (`infile`) and ASCII writer (`outfile`) | `infile id str20 name score using "scores.raw", clear` | — |
| `clear` / `discard` | `clear [mata\|results\|matrix\|programs\|all\|*]`; `discard` drops loaded ado programs while preserving active script programs | `clear all` | — |
| `preserve` / `restore` | Stack-based snapshot/restore of active dataset (`restore [, not\|preserve]`) | `preserve` … `restore` | — |
| `append` | `append using file [...] [, generate() keep() nolabel nonotes force]`; aligns disjoint columns and widens types | `append using "part2.dta", gen(src)` | [append.md](specs/append.md) |
| `merge` | `merge {1:1\|m:1\|1:m} keys using file [, generate() nogenerate noreport nolabel nonotes sorted keepusing() update replace assert() keep() force]` plus legacy Stata 10 `merge keys using file, uniq\|uniqusing\|uniqmaster _merge() keep(varlist)`; `_merge` codes `1`–`5` | [module_B_merge_append.do](../corpus/projects/intro-to-stata/files/extensions/module_B_merge_append.do) | [merge.md](specs/merge.md) |
| `joinby` | Pairwise Cartesian join within key groups (`unmatched()`, `_merge()`, `update`, `replace`, `nolabel`, `nonotes`) | `joinby id using "other.dta", unmatched(both)` | — |
| `frame` / `frames` / `frlink` / `frget` | `frame create`/`mkf`, `frame change`/`cwf`, `pwf`, `frame post`, `frame copy`, `frame drop`, `frame dir`, `frames reset`, `frame name: cmd \| { ... }`, `frame put ... , into()`, `frlink {1:1\|m:1} ..., frame()`, `frget ..., from()` | [stringtocode_tests.do](../corpus/projects/davnika-stringtocode/files/stringtocode_tests.do) | — |
| `file` / `filefilter` / `type` | `file open\|read\|write\|seek\|close` (including `_char(#)`, `_n`, `_tab`, `_skip`, `_col`, `_page`, `r(eof)`, `r(loc)`); `filefilter`; `type`/`cat` | [test-programming-primitives.R](../tests/r/testthat/test-programming-primitives.R) | — |
| `copy` / `erase` / `mkdir` / `rmdir` / `cd` / `pwd` | File & directory operations relative to working directory (enforced under `--sandbox`; `cd` skipped under `--ignore-cd`) | `mkdir "out"` / `copy "a.csv" "out/a.csv", replace` | — |
| `adopath` / `findfile` / `which` | Manages runtime `.ado` search paths (`+`, `++`, `-`), resolves files along `cwd`+`adopath` (including SSC single-letter subdirs) into `r(fn)`, and inspects command resolution | `adopath ++ "./ado"` / `findfile "esttab.ado"` | — |
| `confirm` | `confirm [new] file\|variable\|frame`, `confirm [numeric\|string\|str\|int] variable`, `confirm name\|number\|integer\|matrix\|scalar` (supports Windows `confirm file "<dir>/nul"` directory check) | `capture confirm numeric variable price` | — |
| `datasignature` | `datasignature [set\|confirm\|report\|clear] [varlist] [, saving(path[, replace]) reset]`, `datasignature confirm using path [, strict]` (`r(datasignature)`, rc 9 on mismatch) | `datasignature set, saving("sig.dtasig", replace) reset` | — |

---

## 2. Data Transformation, Reshaping, and Metadata

| Command | Supported forms, options & notes | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `generate` (`gen`, `ge`, `g`) | `gen [type] var = exp [if] [in] [, after(var) before(var) nopromote]`; storage types `byte`, `int`, `long`, `float` (default), `double`, `str#`; supports 0-obs datasets, inline running `sum()`, identifier validation, and Stata float coercion | `gen double log_y = ln(y), after(y)` | — |
| `replace` | `replace var = exp [if] [in]`, `replace var[i] = exp`, running `sum()` | `replace wage = . if wage < 0` | — |
| `egen` | Built-in functions (`mean`, `median`, `sd`, `min`, `max`, `sum`/`total`, `count`, `pc`, `rank`, `row*`, `tag`, `group`, `concat`, `cut`, `std`, `pctile`, `iqr`, `mad`, `mode`, `seq`, `fill`, `any*`, `diff`, `ends`, `kurt`, `skew`) plus automatic delegation to user-written `_g<func>.ado` programs on `adopath` | `egen grp_mean = mean(x), by(region)` | [egen.md](specs/egen.md) |
| `xtile` | Quantile binning (`nquantiles(#)` / `nq(#)` / `n(#)`) using Stata percentile cutpoints | `xtile q4 = income, nquantiles(4)` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `levelsof` / `levels` | Collects sorted distinct values (`local()`, `missing`/`miss`, `separate()`, `clean`, `matrow()`); stores `r(levels)`, `r(r)`, `r(N)` | `levelsof rep78, local(cats)` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `split` | Splits a string variable into new variables (`parse()`, `generate()`, `destring`, `limit()`) | `split full_name, parse(" ") gen(part)` | — |
| `expand` | Appends duplicate observations (`[=]exp [if] [in] [, generate(newvar)]`) | `expand 2, gen(is_dup)` | [expand.md](specs/expand.md) |
| `ipolate` | `[by varlist:] ipolate y x [if] [in], generate(newvar) [epolate]`; linear interpolation/extrapolation with duplicate-`x` averaging | `bysort id: ipolate y t, gen(y_imp) epolate` | — |
| `drawnorm` | Multivariate normal simulation (`means()`, `sds()`, `cov()`, `corr()`, `n(#)`, `clear`, `double`, `seed(#)`); rejects non-PD covariance matrices (rc 506) | `drawnorm x1 x2, n(500) cov(V) clear` | — |
| `drop` / `keep` | Drops/keeps variables or observations (`if`/`in`), clears observations when the last variable is dropped, and remaps `sort_order` | `keep if !missing(wage)` | — |
| `collapse` | Grouped aggregation (`mean`, `median`/`p50`, `sd`, `sum`, `rawsum`, `count`, `min`, `max`, `first`, `last`, `firstnm`, `lastnm`, wildcard varlists, `by()`) | `collapse (mean) wage (count) n=id, by(sector)` | [collapse.md](specs/collapse.md) |
| `contract` | Collapses dataset to unique key combinations and frequency count `_freq` (`freq()`, `nomiss`) | `contract region educ, freq(cnt) nomiss` | — |
| `reshape` | `reshape wide\|long stubs, i(varlist) j(var) [string]`; unbalanced panels and uniqueness/constancy checks | [test-reshape.R](../tests/r/testthat/test-reshape.R) | [reshape.md](specs/reshape.md) |
| `xpose` | `xpose, clear [varname format promote]`; transposes numeric variables into `v1`..`vN` (plus optional `_varname`) | `xpose, clear varname` | — |
| `sort` / `gsort` | Ascending (`sort`) and mixed ascending/descending (`gsort [+\|-]var`, `mfirst`) sorting with Stata missing ordering | `gsort -income id` | — |
| `order` / `move` | Reorders variables (`first`, `last`, `before(var)`, `after(var)`, wildcard expansion), directional `move var1 var2`, and remaps `sort_order` | `order id year, first` / `move x lastvar` | — |
| `rename` (`ren`) | `rename old new`, `rename (olds) (news)`, `, upper \| lower` with Stata identifier validation | `rename (x1 x2) (age tenure)` | — |
| `compress` / `recast` | `compress [varlist] [, nocoalesce]` shrinks storage without loss; `recast type varlist [, force]` safely promotes/demotes | `compress` / `recast double id` | [recast.md](specs/recast.md) |
| `destring` / `tostring` | `destring [varlist], gen()\|replace [ignore() force percent dpcomma float]`; `tostring varlist, gen()\|replace [format() usedisplayformat]` | [test-data-conversions.R](../tests/r/testthat/test-data-conversions.R) | [data-conversions.md](specs/data-conversions.md) |
| `encode` / `decode` | Alphabetical `1..K` encoding with value labels (`encode`) and inverse string decoding (`decode`) | `encode state, gen(state_id)` | [data-conversions.md](specs/data-conversions.md) |
| `recode` | Ordered `(lhs = rhs)` rules (`val`, `a/b`, `min/b`, `a/max`, `missing`, `nonmissing`, `else`, `generate()`) | `recode age (min/29=1) (30/59=2) (60/max=3), gen(age_grp)` | [data-conversions.md](specs/data-conversions.md) |
| `clonevar` | Copies values, storage type, format, variable label, and value label | `clonevar y_copy = y` | [utility-commands.md](specs/utility-commands.md) |
| `isid` | Verifies unique non-missing key combinations (`sort`, `missok`) | `isid firm_id year, sort` | [utility-commands.md](specs/utility-commands.md) |
| `mvencode` / `mvdecode` | Converts between `.`/`.a`–`.z` missings and numeric sentinel codes (`mv()`, `override`) | `mvdecode x1 x2, mv(-99 = .a \ -98 = .b)` | [utility-commands.md](specs/utility-commands.md) |
| `format` (`form`, `fo`) | `format varlist %fmt` or `format %fmt varlist` (numeric `%w.df`/`%0w.df`/`%w.0g`/`%w.dg`/`%w.dgc`/`%w.0fc`, date `%td`/`%tm`/`%tq`/`%tc`, string `%#s`) | `format date %tdCCYY-NN-DD` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `label` (`la`, `lab`) | `label variable` (80-byte truncation), `label define`, `label values`, `label drop`, `label data`, `label dir` (`r(names)`), `label save ... using file [, replace]` | [02_cleaning_missings.do](../corpus/projects/intro-to-stata/files/code/02_cleaning_missings.do) | — |
| `char` | `char [define] var[cname] text`, `char rename`, `char copy`, persisted in `.dta` and readable via `: char` & Mata `st_global()` | `char x[omit] 2` | — |
| `input` | Inline data entry (`input [type] varlist ... end`) supporting numeric, fixed-string, quoted values, and extended missings in scripts and REPL | [test-timeseries-and-input.R](../tests/r/testthat/test-timeseries-and-input.R) | — |
| `set` | `obs`, `seed`, `rngstate`, `matsize`, `type float\|double`, `level`, `dp period\|comma`, `varabbrev on\|off`, `more`, `rmsg`, `sortseed`, `linesize`, `trace`, `maxiter`, `checksum`, `niceness`, `mem`, `scheme`, `matadebug`/`matalnum`/`mataoptimize`/`matafavor`/`matastrict` | `set seed 123456789` / `set type double` | — |

---

## 3. Descriptive Statistics, Tabulation, and Hypothesis Tests

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `count` | `count [if] [in]`; stores `r(N)` | `count if female == 1` | — |
| `describe` (`des`, `d`) / `ds` | `describe [varlist] [using file] [, varlist]` (`r(N)`, `r(k)`, `r(datalabel)`, `r(sortlist)`, `r(varlist)`); `ds [varlist] [, not has(t[ype] numeric\|string\|strl\|byte\|int\|long\|float\|double\|str# \| vallab name) alpha]` (`r(varlist)`, rc 111 on unmatched varlist) | `ds, has(type numeric)` | [describe-list.md](specs/describe-list.md) |
| `list` (`li`, `l`) | `list [varlist] [if] [in] [, clean noobs]` | `list id wage in 1/10, clean noobs` | [describe-list.md](specs/describe-list.md) |
| `codebook` / `misstable` | `codebook [varlist] [if] [in]`; `misstable summarize [varlist] [if] [in]` | `misstable summarize` | [estimates-codebook.md](specs/estimates-codebook.md) |
| `duplicates` | `duplicates report\|tag\|drop [varlist] [if] [in] [, generate(var) force]` (`r(N)`, `r(unique_value)`, `r(N_drop)`) | `duplicates tag id year, gen(dup)` | [duplicates.md](specs/duplicates.md) |
| `summarize` (`sum`, `su`) | `[varlist] [weight] [if] [in] [, detail meanonly separator(#)]`, factor-variable expansion (`i.var`, `ibn.var`, `ib#.var`), `by`/`bysort`; weights `fw`/`iw`/`aw`/`pw`; stores `r(N)`, `r(sum_w)`, `r(mean)`, `r(Var)`, `r(sd)`, `r(min)`, `r(max)`, `r(sum)`, `r(p1)`..`r(p99)`, `r(skewness)`, `r(kurtosis)` | `bysort foreign: sum price [aw=weight], detail` | [summarize.md](specs/summarize.md) |
| `tabstat` | `tabstat varlist [weight] [if] [in] [, statistics() by() save]` (`n`/`count`, `mean`, `sd`, `variance`, `cv`, `min`, `max`, `sum`, `median`/`p50`, `p10`/`p25`/`p75`/`p90`; `r(StatTotal)`, `r(Stat1..K)`) | `tabstat mpg weight, stat(mean sd p50) by(foreign) save` | [ttest-tabstat-rng.md](specs/ttest-tabstat-rng.md) |
| `tabulate` (`tab`, `ta`) / `tab1` / `tab2` | One-way & two-way `[fweight] [if] [in] [, generate(stub) missing nolabel summarize(var) chi2 row col cell sort matcell() matrow() matcol()]`; stores `r(N)`, `r(r)`, `r(c)`, `r(chi2)`, `r(p)` | `tabulate rep78 foreign, chi2 row matcell(C)` | [tabulate.md](specs/tabulate.md) |
| `table` / `tabdisp` | Stata 17–19 `table rowvar [colvar] [if] [in] [, stat(stat var) ... nformat(%fmt) nototals]` (including parenthesized `(row) (col)` specs); `tabdisp` displays formatted 1D/2D/3D tables | [replicate.do](../corpus/projects/pengzhenli-tfsc2019-replication/files/replicate.do) | — |
| `correlate` (`corr`) / `pwcorr` | Listwise (`correlate`) and pairwise (`pwcorr`) Pearson correlations `[weight] [if] [in]`; stores `r(N)`, `r(rho)`, `r(C)` | `pwcorr price mpg weight` | [correlate.md](specs/correlate.md) |
| `_pctile` / `cumul` | `_pctile var [weight] [if] [in] [, percentiles() nquantiles()]` (`r(r1)`..`r(rk)`); `cumul var, gen(newvar) [freq equal]` | `_pctile wage, p(10 50 90)` | — |
| `ttest` / `ttesti` / `cii` | One-sample and two-sample equal/Welch t-tests (dataset & immediate); immediate binomial Clopper–Pearson/Wald and normal-mean CIs (`cii`) | `ttest mpg, by(foreign) unequal` | [ttest-tabstat-rng.md](specs/ttest-tabstat-rng.md) |
| `prtest` | One-sample and two-sample proportion z-tests (`r(N)`, `r(P)`, `r(z)`, `r(p)`, `r(p_l)`, `r(p_u)`) | `prtest call, by(black)` | [prtest.md](specs/prtest.md) |
| `mean` / `total` | `e-class` mean & total estimation (`over()`, `vce(analytic\|cluster var)`, `level()`) with full joint `e(b)` and `e(V)` | `mean wage, over(region) vce(cluster psu)` | [mean.md](specs/mean.md) |
| `oneway` / `loneway` / `anova` | One-way ANOVA (`oneway`), large one-way ANOVA with ICC (`loneway`: `r(rho)`, `r(sd_b)`, `r(sd_w)`), and factorial `anova depvar terms` (`e(cmd)="anova"`, `e(F)`, `e(df_m)`, `e(df_r)`) | `anova y group c.age` | — |
| Nonparametric & distributional tests | `ranksum`, `signrank`, `kwallis`, `spearman`, `ktau`, `sdtest`, `robvar` (Levene/Brown–Forsythe `W0`/`W50`/`W10`), `sktest`, `swilk`, `sfrancia`, `ksmirnov` | [test-diagnostics-rank-sdtest.R](../tests/r/testthat/test-diagnostics-rank-sdtest.R) | — |
| `power twomeans` | Unclustered and cluster-randomized two-sample means power & sample size (`diff()`, `sd()`, `power()`, `alpha()`, `n()`, `k1()`, `k2()`, `m1()`, `m2()`, `rho()`, `cluster`) | `power twomeans 10 12, sd(4) power(0.8)` | — |

---

## 4. Regression, Panel, Time-Series, Survival, Multilevel, Survey, and Causal Estimation

### 4.1 Linear, Instrumental Variables, Quantile, and Robust Models

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `regress` (`reg`) | Rank-tracking Householder QR OLS; `[aw=]`/`[fw=]`/`[pw=]`/`[iw=]`; factor & interaction terms (`i.v`, `ib#.v`, `c.a#c.b`, `c.a#i.b`, `c.a##i.b`); `noconstant`, `depname()`, `level()`; `vce(ols\|robust\|hc2\|hc3\|cluster v1 [v2 ...]\|bootstrap)`; stores `e(b)`, `e(V)`, `e(N)`, `e(N_clust)`, `e(r2)`, `e(r2_a)`, `e(F)`, `e(rmse)`, `e(sample)`, `r(table)` | `regress lwage educ c.exper##c.exper i.region, vce(cluster state)` | [regress.md](specs/regress.md) |
| `areg` | Absorbed fixed-effects linear regression (`absorb(var)`) via weighted within-group demeaning (`aw`/`fw`/`pw`/`iw`), OLS/HC1/CR1 VCE, `predict, d\|xbd` | `areg y x1 x2 [aw=w], absorb(firm_id) vce(cluster firm_id)` | [areg.md](specs/areg.md) |
| `ivregress 2sls` | Two-stage least squares IV with large-sample and `, small` HC1/CR1 inference | [06_fe_2sls.do](../corpus/projects/eu-regional-ageing-productivity-stata/files/do/06_fe_2sls.do) | [ivregress.md](specs/ivregress.md) |
| `rreg` / `qreg` (`_qreg`) | Robust IRLS regression (`rreg`, Cook's D + Huber/Tukey biweight, `genwt()`); quantile regression (`qreg, quantile(#)`) with Koenker–Bassett SEs | `qreg price weight mpg, quantile(0.75)` | — |
| `sureg` / `mvreg` | Zellner's SUR (`sureg (eq1) (eq2) [, isure small dfk dfk2 corr]`) and multivariate OLS (`mvreg y1 y2 = x1 x2 [, corr]`) with `e(Sigma)` and Breusch–Pagan test | [test-prais-sureg-ststest.R](../tests/r/testthat/test-prais-sureg-ststest.R) | — |
| `xi` | Legacy indicator/interaction expansion prefix (`xi: cmd ... i.var`, `char var[omit]`, `prefix()`) | `xi: regress y x i.group` | — |

### 4.2 Binary, Fractional, Count, Categorical, Censored, and Selection Models

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `logit` / `probit` / `cloglog` | Binary MLE (`noconstant`, `or` for `logit`, `fw`/`iw`/`pw`, `vce(oim\|robust\|cluster var)`, `noheader`, `notable`, `level()`); `predict, pr\|xb\|score` | `logit call black female i.city, or vce(cluster adid)` | [logit-probit.md](specs/logit-probit.md) |
| `fracreg` | Fractional response QMLE (`fracreg logit\|probit depvar [indepvars]`) with robust/clustered VCE | `fracreg logit share x1 x2, vce(robust)` | — |
| `poisson` / `nbreg` | Count MLE (`poisson`) and Negative Binomial NB2 MLE (`nbreg`, `/lnalpha`, `e(alpha)`, LR test of `alpha = 0`) with `irr`, `exposure()`, `offset()`, OIM/robust/cluster VCE | `nbreg visits age female, exposure(days) irr` | — |
| `ologit` / `oprobit` | Ordered logit/probit MLE with `/cut1`..`/cutK`, `or` (`ologit`), `offset()`, `predict, outcome(#)` | `ologit rating x1 x2, or` | — |
| `mlogit` | Multinomial logit MLE with `baseoutcome(#)`, `rrr`, `eq:var` indexing, `predict, outcome(#)` | `mlogit choice x1 x2, baseoutcome(1) rrr` | — |
| `clogit` | Conditional (fixed-effects) logit via exact Krailo–Pike recursion (`group()`, `strata()`, `offset()`, `or`, replay) | `clogit y x1 x2, group(pair_id) or` | — |
| `glm` | Generalized linear models (`family(gaussian\|binomial\|poisson\|gamma)` × `link(identity\|logit\|probit\|log)`, `eform`) | `glm y x1 x2, family(gamma) link(log) vce(robust)` | — |
| `tobit` / `truncreg` | Left/right censored normal MLE (`tobit, ll() ul()`) and truncated normal MLE (`truncreg, ll() ul()`) with `/sigma` | `tobit hours wage age, ll(0)` | — |
| `zip` / `zinb` | Zero-inflated Poisson (`zip`) and NB2 (`zinb`) MLE (`inflate(varlist \| _cons)`, `probit`, `exposure()`, `offset()`, `irr`) | [test-zinb-ksmirnov-swilk.R](../tests/r/testthat/test-zinb-ksmirnov-swilk.R) | — |
| `heckman` | Sample-selection model: full MLE (`/athrho`, `/lnsigma`, `e(rho)`, `e(sigma)`, `e(lambda)`) and Heckman (1979) `, twostep` with exact two-step VCE | `heckman wage educ age, select(married children educ) twostep` | — |

### 4.3 Panel, Time-Series, and Multivariate Models

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `xtset` / `xtdescribe` | Declares panel & optional time variable (`delta()`, `r(balanced)`, `r(imin)`/`r(imax)`, `r(tdelta)`, `_dta[_TSpanel]`/`_dta[_TStvar]`); `xtdescribe` summarizes panel patterns | `xtset country year` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `xtreg` | Panel fixed-effects (`fe`, automatic panel-clustered VCE on `robust`, `e(r2_w)`, `e(N_g)`, `e(ivar)`, `e(tvar)`) and Swamy–Arora GLS random-effects (`re`, `theta`, `i(panelvar)`, GLS `e(rmse)`, finite-sample panel-clustered `vce(robust)`) | [0_analyze.do](../corpus/projects/bbieri-stataprojecttemplate/files/Code/2_Analysis/0_analyze.do) | — |
| `xtregar` / `xtgls` | Baltagi–Wu (1999) fixed-effects AR(1) (`xtregar, fe rhotype() lbi`) and Parks/Kmenta panel FGLS/IGLS (`xtgls, panels(iid\|het\|corr) corr(ind\|ar1\|psar1) igls`) | [run_analysis.do](../corpus/projects/aliye-nezhad-nordic-gdp-health-panel-stata/files/replication/run_analysis.do) | — |
| `xtivreg` / `xtlogit` / `xtpoisson` | Panel FE 2SLS (`xtivreg ..., fe`), conditional FE logit (`xtlogit ..., fe`), and conditional FE / Gamma RE Poisson (`xtpoisson ..., fe\|re`) | [test-newey-xtlogit-xtpoisson.R](../tests/r/testthat/test-newey-xtlogit-xtpoisson.R) | — |
| `tsset` / `fillin` / `tsfill` / `tsappend` / `tsreport` | Declares time series (enabling `L.`, `L#.`, `F.`, `D.`, `S.`, `L(a/b).(vars)`, `tin()`/`twithin()`), completes Cartesian/time grids, extends time periods (`tsappend, add(#)`), and audits gaps (`tsreport`) | `tsset year` / `gen dy = D.y` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `newey` / `prais` | Newey–West (1987) HAC OLS (`newey ..., lag(#)`) and Prais–Winsten / Cochrane–Orcutt AR(1) GLS (`prais ..., corc twostep`) | `newey y x1 x2, lag(4)` | — |
| `dfuller` / `pperron` / `varsoc` / `var` | Augmented Dickey–Fuller & Phillips–Perron unit-root tests (MacKinnon p-values), VAR lag-order selection (`varsoc`), and multivariate `var` | [test-dates-dfuller-pperron-var.R](../tests/r/testthat/test-dates-dfuller-pperron-var.R) | — |
| `factor` / `alpha` | Principal-component factor analysis (`factor ..., pcf` + `predict` scores) and Cronbach's alpha reliability (`alpha ..., std item gen()`) | `alpha q1-q5, std item` | — |

### 4.4 Survival, Multilevel, Survey, Causal Inference, and Multiple Imputation

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `stset` / `stcox` / `sts test` | Survival setup (`_st`, `_d`, `_t`, `_t0`), Cox PH partial-likelihood MLE (`breslow`, `efron`, `nohr`, Lin–Wei robust/cluster VCE), and log-rank / Wilcoxon / Tarone–Ware / stratified tests | [test-survival-mixed.R](../tests/r/testthat/test-survival-mixed.R) | — |
| `mixed` (`xtmixed`) / `melogit` / `mepoisson` | Linear mixed-effects (ML/REML via Woodbury, Liang–Zeger cluster-robust `vce(robust)`/`vce(cluster ...)`, `estat icc`), multilevel logit (15-pt GH quadrature, `estat icc`), and multilevel Poisson (adaptive GH quadrature `mvaghermite`) | [Replication DoFile.do](../corpus/projects/msantos8-repeated-measures/files/Replication%20DoFile.do) | — |
| `svyset` / `svy:` | Taylor-linearized stratified PSU variance (`svyset psu [pweight=w], strata(s)`), `subpop()`, adjusted Wald `e(F)` across `regress`, `logit`, `logistic`, `probit`, `poisson`, `mean`, `total`, `proportion` | [test-svy-extended.R](../tests/r/testthat/test-svy-extended.R) | — |
| `teffects` | `ra`, `ipw` (Hájek), and doubly-robust `aipw` with exact stacked GMM robust VCE (`ate`, `atet`, `pomeans`) | [test-teffects-didregress.R](../tests/r/testthat/test-teffects-didregress.R) | — |
| `didregress` / `xtdidregress` | Two-way fixed-effects DiD with group-clustered SEs (`group()`, `time()`) | `didregress (y x) (treated), group(id) time(year)` | — |
| `mi` suite | `mi set (wide\|mlong\|flong)`, `register`, `query`, `describe`, `unset`, `passive`, `impute (regress\|pmm\|logit\|poisson\|ologit\|mlogit\|mvn\|monotone\|chained)` with `by()`, `estimate` (Rubin's Rules & Barnard–Rubin df), `convert`, `extract`, `test`, `xeq` | [test-mi.R](../tests/r/testthat/test-mi.R) | — |

### 4.5 Postestimation, Diagnostics, Stored Estimates, and Tables

| Command | Supported forms, options & stored results | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `predict` / `_predict` | Postestimation across all built-in estimators (`xb`, `stdp`, `residuals`/`res`, `pr`, `n`, `ir`, `score`, `d`, `xbd`, `outcome(#)`, `if e(sample)`), name-based column re-resolution for counterfactuals, automatic dispatch to user-written `e(predict)` programs, and low-level `_predict` | `predict double yhat if e(sample), xb` | [regress.md](specs/regress.md) |
| `margins` | Average and at-means marginal effects (`dydx()`, `at()`, `atmeans`), factor & interaction margins (`margins A`, `margins A#B`), arbitrary `expression()` with `xb()`/`predict(xb)`, delta-method SEs, `r(table)`, and `, post` | `margins, dydx(x1 i.group) post` | — |
| `contrast` | Joint Wald F / chi2 factor and interaction contrasts after estimation (`contrast var`, `contrast A#B`), storing `r(F)`/`r(chi2)`, `r(df)`, `r(p)` | [Replication DoFile.do](../corpus/projects/msantos8-repeated-measures/files/Replication%20DoFile.do) | — |
| `lincom` / `nlcom` | Linear (`lincom`) and delta-method nonlinear (`nlcom`, `, post`) parameter combinations on built-in or `ereturn post` `eclass` models | `lincom x1 + 2*x2` | [test-lincom.md](specs/test-lincom.md) |
| `test` / `testnl` | Single/joint Wald F & chi2 tests (`test varlist`, `test exp = exp`, `test [eq]var`, `test [#1]`, `test (...) (...)`) and nonlinear Wald tests (`testnl`) | `test (x1 = 0) (x2 = x3)` | [test-lincom.md](specs/test-lincom.md) |
| `estat` / `hausman` | `estat hettest [, rhs iid normal]`, `vif`, `dwatson`, `bgodfrey [, lags() nomiss0]` (populating both scalar `r(chi2)`/`r(p)` and `1x1` matrices), `durbina [, lags()]`, `gof`, `icc` (after `mixed` and `melogit`), plus automatic dispatch to `e(estat_cmd)`; multivariate `hausman m1 m2\|. [, sigmamore sigmaless constant alleqs force]` | [replicate.do](../corpus/projects/pengzhenli-tfsc2019-replication/files/replicate.do) | — |
| `estimates` / `_estimates` / `est_expand` | `estimates store\|restore\|drop\|clear\|dir\|table\|save\|use` (bit-exact `.ster` snapshots, `_est_<name>` sample markers); `_estimates hold [, restore]` (auto-unhold on program exit) & `unhold [, not]`; `est_expand` | `estimates store m1` / `estimates table m1 m2` | [estimates-codebook.md](specs/estimates-codebook.md) |
| `etable` / `dtable` | Multi-model estimation tables (`etable, showstars` with Stata two-level default `** p<.01, * p<.05`) and balance tables (`dtable`), exporting to `.txt`, `.md`, `.csv`, `.tex`, `.html`, `.xlsx`, and `.docx` | [02_table1.do](../corpus/projects/bertrand-mullainathan-replication/files/do/02_table1.do) | [estimates-codebook.md](specs/estimates-codebook.md) |

---

## 5. Programming, Macros, Control Flow, Resampling, and Matrices

| Construct / Command | Supported forms & notes | Example / Test reference | Spec |
| --- | --- | --- | --- |
| `local` / `global` (`loc`, `glo`, `gl`) | Assignment, `= exp`, `: ext_fn` (`environment`, `label`, `variable label`, `value label`, `char`, `set`, `sortedby`, `word`, `list`, `subinstr`, `length`, `piece`, `di`, `rowname`/`colname`/`roweq`/`coleq`/`rowfullname`/`colfullname`, `rowsof`/`colsof`, `results`, `r(functions)`/`s(...)`); nested macros (`` `a`i'' ``), inline `` `=exp' ``, `$name`/`${name}`, `[U] 18.3.10` `\\` escaping | [module_A_loops_locals.do](../corpus/projects/intro-to-stata/files/extensions/module_A_loops_locals.do) | [programming-primitives.md](specs/programming-primitives.md) |
| `scalar` | `scalar [define] name = exp`, `scalar drop`, `scalar list\|dir`; `scalar(expr)` in expressions | `scalar b1 = _b[x1]` | [programming-primitives.md](specs/programming-primitives.md) |
| `tempfile` / `tempvar` / `tempname` | Auto-cleaned temporary file paths, program-scoped temporary variables, and unique scalar/matrix names | `tempvar touse` / `tempfile tmp` | [programming-primitives.md](specs/programming-primitives.md) |
| `if` / `else if` / `else` / `{ ... }` | Block conditionals (including `if(`, prefixed `qui if ... {`, standalone `{ ... }`) and single-line `if cond cmd` / nested `if c1 if c2 cmd` | `if _N > 0 { sum y }` | — |
| `foreach` / `forvalues` / `while` | `foreach` (`in`, `of local\|global\|varlist\|numlist\|newlist`), `forvalues` (`a/b`, `a(step)b`, `a b : c`, `a b to c`), `while exp { ... }`, `break`, `continue` | `foreach v of varlist x1-x5 { sum \`v' }` | [programming-primitives.md](specs/programming-primitives.md) |
| `program` / `syntax` / `args` | `program [define] name [, rclass eclass sclass sortpreserve]` … `end` (case-sensitive names, ado-private subroutines); full `[P] syntax` (`varlist`/`varname`/`newvarname`/`newvarlist`/`namelist`/`anything`, `=exp`/`=/exp`, `using`, `[if]`, `[in]`, `[aw pw fw iw/]`, typed/default/required/`no<opt>`/`opt(varlist)`/`string asis` options); `args` | [test-syntax-ereturn-sreturn.R](../tests/r/testthat/test-syntax-ereturn-sreturn.R) | [syntax.md](specs/syntax.md) |
| `mark` / `markout` / `marksample` | Sample-indicator creation and missing/factor-variable exclusion (`novarlist`, `strok`, `zeroweight`) | `marksample touse, novarlist` | — |
| `return` / `ereturn` / `sreturn` | `scalar`, `local`, `matrix`, `clear`, `list`, `hidden`, `historical`, `visible`, `ereturn post [, esample() addcons depname() properties()]`, `ereturn repost`, `ereturn display` | [test-syntax-ereturn-sreturn.R](../tests/r/testthat/test-syntax-ereturn-sreturn.R) | [program.md](specs/program.md) |
| `postfile` / `post` / `postclose` | Accumulates computed results row-by-row into a `.dta` dataset | [record_result.do](../corpus/projects/eu-regional-ageing-productivity-stata/files/do/lib/record_result.do) | [postfile.md](specs/postfile.md) |
| `bootstrap` / `simulate` / `bsample` / `statsby` / `rolling` | Nonparametric/clustered/stratified bootstrap VCE (`bootstrap ... : cmd` & `vce(bootstrap)`), in-place resampling (`bsample`), Monte Carlo simulation (`simulate`), grouped `statsby`, and rolling/recursive `rolling` | [test-frames-bootstrap-simulate.R](../tests/r/testthat/test-frames-bootstrap-simulate.R) | — |
| `tokenize` / `gettoken` / `macro` / `c_local` / `numlist` / `unab` | Macro parsing (`parse`, `bind`, `qed`, `match`, `quotes`), `macro shift\|drop`, caller-scope `c_local`, integer/real `numlist [, missingokay]`, `unab lmac : varlist [, min() max()]` | `numlist "0.5(0.5)2.5"` / `unab xs : x*` | — |
| `assert` / `_assert` | Verifies row-wise or scalar condition (`[if] [in] [, rc(#) msg()]`) | `assert price > 0 if !missing(price)` | — |
| `display` (`di`, `dis`) | Scalar expressions, mixed string/expression items, `%fmt`, `_dup(n)`, `_n`/`_newline`/`_n(k)`, SMCL `{c \|}`/`{c +}`/`{c -}`/`{dup}`/`{p}`/`{browse}`/`{stata}`/`{help}` | `di "Mean = " %9.3f r(mean)` | — |
| `do` / `run` / `include` / `exit` / `log` | Nested script execution (`include ..., adopath`), `exit [exp] [, clear]`, and `log using file [, replace append text smcl name()]` / `log close` | `log using "run.log", text replace` | — |
| `version` / `timer` / `pause` / `cscript` / `cls` / `about` / `sysdir` | `[P] version` (`version #`, `version #: cmd`), `[P] timer on\|off\|clear\|list` (preserving `r()`), `pause`, `cscript`, `cls`, `about`, `sysdir` | `version 19: regress y x` | [version.md](specs/version.md) |
| Prefixes & delimiters | `capture`/`cap`, `quietly`/`qui`, `noisily`/`noi`/`n` (including colon forms `qui:`/`cap:`/`noi:`), `by`/`bysort`, `novarabbrev`/`varabbrev`, `break`; comments `*`, `//`, `/* ... */`, `///`, compound quotes `` `"..."' ``, `#delimit ;` / `#delimit cr` | `bysort id (t): gen lag_y = y[_n-1]` | — |
| `matrix` / `matlist` / `mat_capp` / `svmat` / `mkmat` / `putmata` / `getmata` | `matrix [define] A = expr` (`J()`, `I()`, `nullmat()`, `diag()`, `vecdiag()`, `syminv()`/`invsym()`/`inv()`, `det()`, `trace()`, `corr()`, bracket literals `[1,2\3,4]`, transpose `'`, slicing & submatrix assignment `A[r,c] = B`, `,` hcat, `\` vcat, preserving `.` and `.a`–`.z` extended missings), `matrix accum`, `rownames`/`colnames`/`roweq`/`coleq`, `rename`, `drop`, `list`, `dir`, `matlist`, `mat_capp`, bidirectional `svmat`/`mkmat`/`putmata`/`getmata (v1 v2)=M` | [test-mata.R](../tests/r/testthat/test-mata.R) | — |
| Low-level ado programming helpers | `_get_diopts`, `_get_eformopts`, `_coef_table`, `_coef_table_header`, `_prefix_display`, `_dots`, `_on_colon_parse`, `_parse comma`, `_return hold\|restore`, `_getfilename`, `_iv_parse`, `_nobs`, `_nostrl`, `_fv_check_depvar`, `_rmcoll`/`_rmcollright`, `fvexpand`, `fvrevar`, `unopvarlist`, `_ms_parse_parts`, `_ms_findomitted`, `_ms_omit_info`, `_ms_build_info`, `_ms_lf_info`, `_vce_parse`, `_vce_parserun`, `mlopts`, `opts_exclusive`, `_xtreg_chk_cl2`, `._tab` table objects, class arrays (`.a = {}`, `.a.Arrpush`/`.Arrpop`/`.Arrdropall`) | [esttab.ado](../corpus/projects/estout-benjann/files/esttab.ado), [csdid2.ado](../corpus/projects/csdid2-friosavila/files/csdid2.ado) | — |

---

## 6. Mata Programming Engine

Dodo includes a tree-walking Mata interpreter (`src/mata/`) invoked via `mata:` … `end`, `mata: expr`, `mata { ... }` / `m { ... }`, `mata drop fn()`, `mata rename old new`, `mata which fn()`, or `run file.mata`.

| Area | Supported capabilities | Example / Test reference |
| --- | --- | --- |
| Language, types & OOP | Functions (optional `function` keyword, optional `\|` params, true call-by-reference slot aliasing across variables & dereferenced pointers `*p`, ado-private function namespaces), `struct`s (including struct-matrix `S.field` -> `S[1,1].field`), `external` globals (`findexternal`, `crexternal`, `rmexternal`), classes & inheritance (`extends`, `super.method()`, `Class::method`, `virtual`/`final`, `public:`/`private:`/`protected:`, `this`, class matrices `ClassName(r, c)`), general live-aliased pointers (`&var`, `*p`, `p->field`, `NULL`, `(*f)(args)`, pointer matrices `J(r, c, NULL)`), `asarray_*()` & `class AssociativeArray`, `(void)` casts, `::name()` global calls, postfix/prefix `++`/`--`, ternary `?:`, `%21x` hex floats, range subscripts `[| |]` and open-ended `X[1..., ...]`, broadcasting colon ops, implicit transpose multiplication (`X'X`), and Stata macro expansion inside `mata:` blocks | [test-mata-corpus.R](../tests/r/testthat/test-mata-corpus.R) |
| Linear algebra & decompositions | `invsym()`, `luinv()`, `cholinv()`, `pinv()`, `inv()`, `cholesky()`, `det()`, `blockdiag()`, scaled Householder `qrd()`, `norm()`, `rank()`, `cond()`, `symeigensystem()`/`_symeigensystem()`/`symeigenvalues()`, general real square `eigensystem()`/`_eigensystem()`/`eigenvalues()` (Hessenberg + Francis double-shift QR), scaled One-Sided Jacobi `svd()`/`fullsvd()`/`svdsv()`, `cholsolve()`, `lusolve()`, `cross()`/`quadcross()`/`crossdev()`/`quadcrossdev()`, `meanvariance()`/`quadmeanvariance()`, `correlation()`, `convolve()`, `makesymmetric()`, `vec()`, `rowshape()`/`colshape()` (transmorphic), `lowertriangle()`/`uppertriangle()`, `e(i, n)` | `mata: A = (4,1\1,3); symeigensystem(A, V=., L=.)` |
| Complex numbers, polynomials & FFT | Complex matrices `CMat`, `1i` literals, `C()`, `Re()`, `Im()`, `Conj()`, `arg()`, `abs()`, `exp()`, `^`/`:^`, `polyadd()`, `polymult()`, `polyderiv()`, `polyinteg()`, `polyeval()`, `polyroots()` (Aberth–Ehrlich with exact conjugate-pair symmetrization for real polynomials), radix-2 Cooley–Tukey `fft()`/`invfft()` with DFT fallback | [regsensitivity.ado](../corpus/projects/mattmasten-regsensitivity/files/regsensitivityStataPackage/regsensitivity.ado) |
| Optimization & differentiation | `[M-5] optimize()` (`optimize_init*`, `optimize`, `_optimize`, `optimize_result_*`), single-equation `d2` `moptimize()`, `[M-5] deriv()` (`deriv_init*`, `deriv`, `_deriv`, `deriv_result_*` for `"d"`/`"t"`/`"v"` evaluators) | [test-mata-enriched.R](../tests/r/testthat/test-mata-enriched.R) |
| Sorting, panels & combinatorics | `order()`, `sort()`, `invorder()`, `_collate()`, `uniqrows()`, `select()`, `selectindex()`, `minindex()`, `maxindex()`, `panelsetup()` (numeric & string), `panelsum()`, `panelsubmatrix()`, `panelstats()`, `cvpermutesetup()`/`cvpermute()`, `range()`, `rangen()`, `minmax()`, `colminmax()`, `colmissing()`, `quadsum()`/`quadcolsum()`/`quadrowsum()`, `runningsum()`/`quadrunningsum()`, `editvalue()`/`edittozero()`/`edittozerotol()`, `hash1()` | [ftools.mata](../corpus/projects/ftools-sergiocorreia/files/src/ftools.mata) |
| Stata data & macro bridge | `st_data()`/`_st_data()`, `st_sdata()`/`_st_sdata()`, `st_store()`/`_st_store()`, `st_sstore()`/`_st_sstore()`, `st_view()`/`st_sview()` (live writeback, `k x 2` ranges, `selectvar`, factor tokens `1.x`/`0b.x`/`o.x`), `st_subview()`, `isview()`, `st_addvar()`/`_st_addvar()`, `st_dropvar()`/`_st_dropvar()`, `st_addobs()`, `st_dropobsif()`, `st_varindex()`/`_st_varindex()`, `st_varname()`, `st_vartype()`/`st_varformat()`/`st_varlabel()`/`st_varvaluelabel()`/`st_vlexists()`/`st_vlload()`/`st_vlmap()`/`st_vlmodify()`/`st_vldrop()`, `st_isname()`, `st_matrix()`/`st_replacematrix()` (preserving `.a`–`.z` extended missings and canonicalized stripes), `st_numscalar()` (preserving `.a`–`.z`), `st_local()`, `st_global()`, `st_dir()`, `st_macroexpand()`, `st_rclear()`/`st_eclear()`/`st_sclear()`, `st_tempname()`/`st_tempfilename()`, `c()`, `findfile()`, `stata()`/`_stata()` | [cfout.ado](../corpus/projects/cfout-povertyaction/files/cfout.ado) |
| Strings, dates, I/O & RNG | `sprintf()` (incl. `%#us`/`%#uds` & `%td`/`%tm`/`%tq` dates), `printf()`, `errprintf()`, `display()`, `displayflush()`, `liststruct()`, `assert()`, `tokens()`/`invtokens()`/`tokeninit()`/`tokenset()`/`tokenqchars()`, `strofreal()`/`_strtoreal()`, `subinword()`, `strmatch()`, `char()`/`uchar()`/`ascii()`, `substr()`/`usubstr()`/`udsubstr()`, `strpos()`/`strrpos()`/`ustrrpos()`, `udstrlen()`, `ustrinvalidcnt()`, `ustrfrom()`/`ustrto()`, `regex*()`/`ustrregex*()`, elementwise calendar functions (`mdy`, `date`, `year`, `month`, `day`, `dofm`, `mofd`, …), `cat()`, `fread()`/`fwrite()`/`_unlink()`/`dir()`/`pwd()`/`chdir()`/`_rmdir()`/`pathisabs()`/`pathisurl()`/`pathsplit()`/`pathsuffix()`, `uniform()`/`runiformint()`/`rnormal()` (with matrix broadcasting)/`rpoisson()`/`rseed()`/`unorder()` | [mrmedian.ado](../corpus/projects/mrrobust-remlapmot/files/mrmedian.ado) |

**Verified real-world Mata & ado ecosystems:** Unmodified community packages verified end-to-end against Stata ground truth or independent R oracles include `benjann/moremata` (all 90 `.mata` sources), `benjann/estout`, `benjann/colrspace` (220/220 round-trips), `benjann/oaxaca`, `benjann/robstat`, `benjann/robreg`, `benjann/reldist`, `benjann/dstat`, `benjann/ebalfit`, `benjann/riflogit`, `benjann/ipwlogit`, `sergiocorreia/ftools`, `sergiocorreia/reghdfe`, `friosavila/csdid2`, `borusyak/did_imputation`, `damiancclarke/eventdd`, `damiancclarke/rwolf`, `anddis/med4way`, `mattmasten/regsensitivity`, `remlapmot/mrrobust`, `juksentang/preleveldose`, `povertyaction/cfout`, `povertyaction/tamerge`, and 155+ additional corpus projects under `corpus/projects/`.

**Not yet implemented in Mata:** `.mlib` binary archives, `uniformseed()` (legacy KISS RNG), and multi-equation/`d0`/`d1`/`lf`/`gf` `moptimize()` evaluators.

---

## 7. Expressions, Operators, and Functions

| Category | Supported items | Example / Test reference |
| --- | --- | --- |
| Operators (`[U] 13.2.5`) | `!`/`~`, `^`, unary `-`/`+`, `/` and `*` (incl. string duplication `"a" * 3`), `-` and `+` (incl. string concatenation), overflow-to-missing arithmetic, relational (`!=`/`~=`, `>`, `<`, `<=`, `>=`, `==` with Stata missing ordering `finite < . < .a < … < .z`), `&`, `\|` (missing values are truthy per `[U] 13.2.4`), `[expr]` grouping, IEEE-754 hex floats, value-label literals (`"Yes":yesno`) | [test-expressions.R](../tests/r/testthat/test-expressions.R) |
| System variables & accessors | `_n`, `_N`, `_rc`, `_pi`, `_b[term]` (incl. `eq:var` and `/aux`), `_se[term]`, subscripts `var[expr]`, `replay()`, `_by()`, `_byindex()`, `_bylastcall()`, `scalar()`, `r(name)`, `r(mat)[r,c]`, `e(name)`, `e(mat)[r,c]`, `e(sample)`, `s(name)`, staged `return(name)`/`ereturn(name)`/`sreturn(name)` (in both expressions and macro expansion), `c(...)` (`username`, `pwd`, `frame`, `noisily`, `tmpdir`, `adopath`, `type`, `varabbrev`, `changed`, `width`, `alpha`/`ALPHA`, `rngstate`, `rng`, `stata_version`, `version`, `born_date`, `os`, `rc`, `flavor`, `maxvar`, `maxiter`, `matsize`, `max_matsize`, `max_k_theory`, `maxstrvarlen`, `maxstrlvarlen`, `bit`, `current_date`, `current_time`, `maxdouble`/`mindouble`/etc.) | [test-stored-results.R](../tests/r/testthat/test-stored-results.R) |
| Math & special functions | `cond()`, `missing()`, `inlist()`, `inrange()`, `reldif()`, `mreldif()`, `sum()` (running sum), `ln()`/`log()`, `log10()`, `exp()`, `invlogit()`, `logit()`, `cloglog()`, `invcloglog()`, trig & hyperbolic (`sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`), `sqrt()`, `abs()`, `floor()`, `ceil()`, `round()`, `int()`, `trunc()`, `mod()`, `sign()`, `float()`, `min()`/`max()` (missing-ignoring), `comb()`, `factorial()`, `lnfactorial()`, `lngamma()`, `maxbyte()`..`maxdouble()` / `minbyte()`..`mindouble()` | `gen double z = ln(comb(10, 3))` |
| Distributions & RNG | `normal()`, full double-precision `invnormal()`, `normprob()`, `ttail()`, `tprob()`, `invt()`, `invttail()`, `Ftail()`, `chi2()`, `chi2tail()`, `invchi2()`, `invchi2tail()`, `tukeyprob()`, `invtukeyprob()`, `binomial()`, `binomialtail()`, `binomialp()`, `ibeta()`, `invibeta()`, `gammap()`, `invgammap()`; MT64-backed `runiform()`, `runiformint()`, `rnormal()`, `rbinomial()`, `rgamma()`, `rbeta()`, `rpoisson()` | [preleveldose_fieller.ado](../corpus/projects/juksentang-preleveldose/files/preleveldose_fieller.ado) |
| Strings, Unicode & regex | `strlen()`, `ustrlen()`, `fmtwidth()`, `strlower()`/`ustrlower()`, `strupper()`/`ustrupper()`, `proper()`/`strproper()`/`ustrtitle()`, `strreverse()`/`reverse()`/`ustrreverse()`, `strtrim()`/`ustrtrim()`, `strltrim()`/`ustrltrim()`, `strrtrim()`/`ustrrtrim()`, `stritrim()`/`ustritrim()`, `strtoname()`/`ustrtoname()`, `ustrnormalize()` (`nfc`/`nfd`/`nfkc`/`nfkd`/`nfkcc`), `ustrinvalidcnt()`, `ustrcompare()`/`ustrcompareex()`, `char()`, `uchar()`, `substr()`, `strpos()`, `strrpos()`/`ustrrpos()`, `subinstr()`, `word()`, `wordcount()`, `plural()`, `fileexists()`, `regexm()`/`regexs()`/`regexr()`, `ustrregexm()`/`ustrregexs()`/`ustrregexrf()`/`ustrregexra()` (with `noc` & look-around), `real()`, `string(x [, fmt])`/`strofreal(x [, fmt])` | [test-string-and-utility.R](../tests/r/testthat/test-string-and-utility.R) |
| Date & time functions | `td()`/`d()`, `tm()`, `tq()`, `mdy()`, `ym()`, `yq()`, `date()`/`daily()`, `clock()` (supporting `#` skip tokens and arbitrary mask orders like `"#MDhms#Y"` and `"hms#MDY"`), `dofc()`, `cofd()`, `hours()`, `minutes()`, `seconds()`, `msofhours()`, `msofminutes()`, `msofseconds()`, `hh()`, `mm()`, `ss()`, `mofd()`/`dofm()`, `qofd()`/`dofq()`, `yofd()`, `year()`, `month()`, `day()`, `quarter()`, `dow()`, `tin()`, `twithin()` | [date_time_tutorial.do](../corpus/projects/fahad-mirza-stata-date-time-tutorial/files/date_time_tutorial.do) |

---

## 8. Graphics, CLI, REPL, Safety, and Packages

| Feature | Supported forms & notes | Example / Test reference | Spec |
| --- | --- | --- | --- |
| Headless SVG graphics | `histogram`, `scatter`, `line`, `tsline`, `twoway (scatter\|line\|connected\|bar)`, `graph export file.svg [, replace]`, `saving(file.svg, replace)` — pure-Rust SVG renderer | [test-graphics-svg.R](../tests/r/testthat/test-graphics-svg.R) | — |
| CLI & execution flags | `dodo run script.do`, `--config`, `--stata-version 19`, `--ignore-cd`, `--allow-gui-noop`, `--sandbox` (blocks `..`, absolute-path, and symlink escapes), `--max-obs`, `--max-loop-iters`, `--timeout-secs` | [test-lexer-sandbox-limits.R](../tests/r/testthat/test-lexer-sandbox-limits.R) | [project-config.md](specs/project-config.md) |
| Interactive REPL & help | `dodo repl` (persistent session with inline `input` and Mata); `dodo help <cmd>` / `dodo --help <cmd> [--open]` showing Dodo syntax and official Stata 19 manual URLs | [test-help-cli.R](../tests/r/testthat/test-help-cli.R) | — |
| Project & package management | `dodo init --project`, `dodo-config.toml` (`[project]`, `[runtime]`, `[packages]` + `adopath` / `[[packages.community]]`), `dodo pkg list`, `dodo pkg sync` (SSC, GitHub, and local `.ado` packages) | [test-pkg.R](../tests/r/testthat/test-pkg.R) | [project-config.md](specs/project-config.md) |
| Accepted no-op stubs | `notes`/`note`/`notes:`/`note:`, `lmbuild`; interactive GUI & non-SVG graph commands (`browse`, `edit`, `kdensity`, `avplots`, `rvfplot`, `marginsplot`, `graph export *.pdf\|*.png`) succeed only when `--allow-gui-noop` is passed | `dodo run script.do --allow-gui-noop` | — |

---

## 9. Runtime Guarantees: Return Codes, Confidence Levels, Weights, and RNG

- **Typed return codes (`_rc`):** Errors carry explicit Stata return codes (`src/errors.rs`), so `capture foobar` sets `_rc = 199`, `capture assert` sets `9`, `capture error N` sets `N`, missing variables set `111`, and missing files set `601`.
- **Shared option validation & coefficient tables:** `src/interpreter/options.rs` validates options across estimation commands and rejects unrecognized or unsupported result-changing options (such as `_pctile, altdef`, `estat bgodfrey, small`, `var, small`, `ranksum, exact`, `ksmirnov, exact`) with rc 198 instead of silently ignoring them. `level(#)` (10–99.99) and `set level #` are honored uniformly across coefficient tables (`t`/`z`, p-values, CIs, and `eform` skipping ancillary `/` parameters).
- **Weights & variable abbreviations:** `summarize` supports `fw`/`iw`/`aw`/`pw` (and `detail` with `fw`); `logit` supports `fw`/`iw`/`pw`; `tabulate` supports `fw` (rejecting non-integer/negative weights with rc 401/402 and other weight types with rc 101). Unique variable abbreviations and wildcards resolve when `set varabbrev on` is active, respecting Stata's case-sensitive variable names.
- **Random numbers:** The default PRNG is Stata's 64-bit Mersenne Twister (`src/rng.rs`). `runiform()` after `set seed #` reproduces Stata bit-for-bit (unit-tested against the values printed in the Stata 19 `[R] set seed` manual entry). Higher-level draws (`rnormal()`, `rbinomial()`, `rpoisson()`, bootstrap resampling, `mi impute`) are deterministic and reproducible from the same MT64 stream, but use Dodo's own transforms rather than Stata's internal transform implementations.
