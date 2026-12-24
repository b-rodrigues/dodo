# Implemented Stata commands and language features

This document tracks the Stata commands, prefixes, expressions, and stored
results currently implemented in **Dodo** (targeting **Stata 19** by default via
`--stata-version 19`).

For planned work and known gaps, see [roadmap.md](roadmap.md). For per-command
clean-room specifications, see `docs/specs/`.

## 1. Data I/O, files, and memory

| Command | Aliases / forms | Supported options & notes | Spec |
| --- | --- | --- | --- |
| `use` | `use filename [if] [in] [, clear]` | Auto-appends `.dta`; restores `_dta[_TStvar]` / `_dta[_TSpanel]` time-series/panel metadata; supports `if`/`in` filtering on load; guards against overwriting data in memory without `, clear` | — |
| `sysuse` | `sysuse filename [, clear]` | Loads bundled/local Stata example `.dta` datasets | — |
| `save` | `save filename [, replace]` | Auto-appends `.dta`; durable atomic temp-file + `sync_all()` + rename; preserves DTA metadata and extended missings (`.a`–`.z`) | — |
| `import delimited` / `insheet` | `import delimited [using] file [, clear delimiters() varnames() stringcols() numericcols()]`, `insheet using file [, comma tab names clear]` | RFC-4180 CSV/TSV stream reader (including quoted embedded newlines and `""` escapes) with numeric/string type inference | [delimited-io.md](specs/delimited-io.md) |
| `export delimited` | `export delimited [varlist] [using] file [if] [in] [, replace delimiter() novarnames]` | RFC-4180 CSV/TSV writer | [delimited-io.md](specs/delimited-io.md) |
| `import excel` | `import excel [using] file [, sheet() cellrange() firstrow clear]` | Excel (`.xlsx`/`.xls`/`.ods`) workbook reader via `calamine` | — |
| `clear` / `discard` | `clear`, `clear all`, `discard` | Clears active dataset in memory (`clear`), or clears loaded programs and stored results (`discard`) | — |
| `preserve` / `restore` | `preserve`, `restore` | Stack-based snapshot/restore of active dataset | — |
| `append` | `append using file [...]` | `generate(newvar)`, `keep(varlist)`, `nolabel`, `nonotes`, `force`; aligns disjoint columns and widens types | [append.md](specs/append.md) |
| `merge` | `merge {1:1 \| m:1 \| 1:m} keys using file` | `generate(newvar)`, `nogenerate`, `noreport`, `nolabel`, `nonotes`, `sorted`, `keepusing(varlist)`, `update`, `replace`, `assert(results)`, `keep(results)`; `_merge` (`1`–`5`) with value labels; enforces key uniqueness | [merge.md](specs/merge.md) |
| `joinby` | `joinby [varlist] using file` | Pairwise Cartesian join within matching key groups; `unmatched(none\|both\|master\|using)`, `_merge(varname)`, `update`, `replace`, `nolabel`, `nonotes` | — |
| `erase` / `copy` / `rmdir` | `erase`/`rm`, `copy src dst [, replace]`, `rmdir dir` | Deletes/copies single files and removes empty directories relative to working directory (sandbox-enforced) | — |
| `mkdir` | `mkdir dirname` | Creates a directory relative to working directory | — |
| `cd` / `pwd` | `cd path`, `pwd` | Changes or prints working directory (`cd` bypassed when `--ignore-cd` is passed) | — |
| `adopath` / `findfile` / `which` | `adopath [+ \| ++ \| - dir]`, `findfile file`, `which cmd` | Manages runtime `.ado` search paths, resolves files along `cwd`+`adopath` into `r(fn)`, and inspects built-in/ado command resolution | — |
| `confirm` | `confirm [new] file`, `confirm [numeric\|string] variable` | Validates files and variables; sets `_rc` under `capture` | — |

## 2. Data transformation and metadata

| Command | Aliases / forms | Supported options & notes | Spec |
| --- | --- | --- | --- |
| `generate` | `gen` | `[type] var = exp [if] [in]`; types `byte`, `int`, `long`, `float` (default), `double`, `str#`; Stata float coercion | — |
| `replace` | `replace var = exp [if] [in]`, `replace var[i] = exp` | Row-wise conditional replacement and left-side subscript assignment with storage-type coercion | — |
| `egen` | `egen [type] var = fn(...) [if] [in] [, options]` | Functions: `mean`, `median`, `sd`, `min`, `max`, `sum`/`total` (`, missing`), `count`, `pc` (`, prop`), `rank` (`, field\|track\|unique`), `rowmiss`, `rownonmiss` (`, strok`), `rowmean`, `rowmin`, `rowmax`, `rowtotal` (`, missing`), `tag` (`, missing`), `group` (`, missing label lname() truncate()`); supports `by`/`bysort`, `, by(varlist)`, and `if`/`in` | [egen.md](specs/egen.md) |
| `xtile` | `xtile newvar = exp [if] [in] [, nquantiles(#)]` | Quantile binning (`nq(#)`, default 2) using Stata percentile cutpoints | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `format` | `format varlist %fmt`, `format %fmt varlist` | Sets variable display format | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `tsset` / `xtset` | `tsset [panel] time`, `xtset panel [time]` | Sorts panel/time series, enables time-series operators (`L.`, `L#.`, `F.`, `D.`, `S.`, grouped `L(a/b).(varlist)`), `tin()`/`twithin()`, and `predict` with TS operators; stores `r(panelvar)`, `r(timevar)`, `r(tmin)`, `r(tmax)` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `fillin` / `tsfill` | `fillin varlist`, `tsfill [, full]` | Completes Cartesian panel grids (creating `_fillin`) and fills time-series gaps per panel or across the full time span | — |
| `input` | `input [type] varlist ... end` | Inline data entry (supports numeric, fixed-string, quoted values, and `.`/`.a`–`.z` missings in `.do` scripts and `dodo repl`) | — |
| `levelsof` | `levelsof var [if] [in] [, local() missing separate() clean]` | Collects sorted distinct values; stores `r(levels)`, `r(r)`, `r(N)` | [xtile-levelsof.md](specs/xtile-levelsof.md) |
| `expand` | `expand [=]exp [if] [in] [, generate(newvar)]` | Appends duplicate copies to end of dataset; `n < 1` or missing treated as `1` | [expand.md](specs/expand.md) |
| `drawnorm` | `drawnorm varlist [, means() sds() n(#) clear double seed(#)]` | Generates normal random variables using active RNG stream | — |
| `recast` | `recast type varlist [, force]` | Safe storage-type promotion/demotion with precision/truncation guard unless `, force` | [recast.md](specs/recast.md) |
| `drop` | `drop varlist`, `drop if ...`, `drop in ...` | Drops variables or observations; remaps `sort_order` | — |
| `keep` | `keep varlist`, `keep if ...`, `keep in ...` | Keeps variables or observations; remaps `sort_order` | — |
| `collapse` | `collapse clist [if] [in] [, by(varlist)]` | Stats: `mean` (default), `median`/`p50`, `sd`, `sum`, `rawsum`, `count`, `min`, `max`, `first`, `last`, `firstnm`, `lastnm` | [collapse.md](specs/collapse.md) |
| `reshape` | `reshape wide\|long stubs, i(varlist) j(var) [string]` | Wide↔long conversion with uniqueness & constant-within-`i` checks and unbalanced-panel support | [reshape.md](specs/reshape.md) |
| `sort` / `gsort` | `sort varlist`, `gsort [+\|-]var ...` | Ascending/descending sorting with Stata missing-value ordering | — |
| `order` | `order varlist [, first last before(var) after(var)]` | Reorders variables and remaps `sort_order` | — |
| `rename` | `rename old new`, `rename (olds) (news)`, `, upper \| lower` | Renames variables with Stata identifier validation | — |
| `compress` | `compress` | Shrinks numeric and fixed-string storage types without data loss | — |
| `destring` | `destring [varlist], {generate() \| replace}` | `ignore("chars")`, `force`; parses strings to `double` | [data-conversions.md](specs/data-conversions.md) |
| `tostring` | `tostring varlist, {generate() \| replace}` | Formats numeric variables to `str#` (`.` -> `"."`) | [data-conversions.md](specs/data-conversions.md) |
| `encode` / `decode` | `encode var, gen(newvar) [label()]`, `decode var, gen(newvar)` | Alphabetical `1..K` encoding with value labels and inverse string decoding | [data-conversions.md](specs/data-conversions.md) |
| `recode` | `recode varlist (rule) ... [if] [in] [, generate()]` | Ordered `(lhs = rhs)` rules (`val`, `a/b`, `min/b`, `a/max`, `missing`, `nonmissing`, `else`) | [data-conversions.md](specs/data-conversions.md) |
| `clonevar` | `clonevar newvar = varname [if] [in]` | Clones values, storage type, format, variable label, and value label name | [utility-commands.md](specs/utility-commands.md) |
| `isid` | `isid varlist [, sort missok]` | Verifies unique non-missing ID keys (optionally sorting) | [utility-commands.md](specs/utility-commands.md) |
| `mvencode` / `mvdecode` | `mvencode varlist, mv(...) [override]`, `mvdecode varlist, mv(...)` | Converts between `.`/`.a`–`.z` missing values and numeric sentinel codes | [utility-commands.md](specs/utility-commands.md) |
| `label` | `label variable`, `label define`, `label values`, `label drop`, `label data` | Round-trips variable labels and value label sets through `.dta` | — |
| `set` | `set obs #`, `set seed #`, `set type float\|double`, `set level #`, `set more off\|on`, `set matadebug\|matalnum\|mataoptimize\|matafavor\|matastrict ...`, `set mem` | Expands observations, seeds PRNG, sets default numeric type and CI level, accepts Mata compiler toggles, rejects unsupported settings | — |
| `contract` | `contract varlist [if] [in] [, freq(name)]` | Collapses dataset to unique combinations and frequency count `_freq` | — |
| `misstable` | `misstable summarize [varlist] [if] [in]` | Summarizes missing-value counts per variable | — |

## 3. Summary, statistics, and estimation

| Command | Aliases / forms | Supported options & stored results | Spec |
| --- | --- | --- | --- |
| `count` | `count [if] [in]` | Stores `r(N)` | — |
| `describe` / `ds` | `des`, `d`, `ds [varlist] [, not has(type numeric\|string) alpha]` | Prints dataset/variable metadata (`describe`: `r(N)`, `r(k)`, `r(datalabel)`, `r(sortlist)`) and lists/filters variables into `r(varlist)` (`ds`, rc 111 on unmatched varlist) | [describe-list.md](specs/describe-list.md) |
| `list` | `li`, `l` | `[varlist] [if] [in] [, clean noobs]`; tabular display of observations | [describe-list.md](specs/describe-list.md) |
| `duplicates` | `duplicates report\|tag\|drop` | `[varlist] [if] [in] [, generate(var) force]`; stores `r(N)`, `r(unique_value)`, `r(N_drop)` | [duplicates.md](specs/duplicates.md) |
| `summarize` | `sum` | `[varlist] [if] [in] [, detail meanonly]`, `by`/`bysort`; stores `r(N)`, `r(sum_w)`, `r(mean)`, `r(Var)`, `r(sd)`, `r(min)`, `r(max)`, `r(sum)` plus `detail` percentiles `r(p1)`..`r(p99)`, `r(skewness)`, `r(kurtosis)` | [summarize.md](specs/summarize.md) |
| `tabulate` | `tab` | One-way & two-way `[if] [in] [, generate(stub) missing nolabel summarize(var) chi2 row col cell]`, `by`/`bysort`; stores `r(N)`, `r(r)`, `r(c)`, `r(chi2)` | [tabulate.md](specs/tabulate.md) |
| `correlate` / `pwcorr` | `cor`, `corr`, `pwcorr` | Listwise (`correlate`) and pairwise (`pwcorr`) Pearson correlations `[if] [in]`; stores `r(N)`, `r(rho)` | [correlate.md](specs/correlate.md) |
| `regress` | `reg`, `regr`, `regre`, `regres` | OLS via rank-tracking Householder QR; weights (`[aw=]`, `[fw=]`, `[pw=]`, `[iw=]`), factor/interaction terms (`i.var`, `ib#.var`, `c.a#c.b`, `c.a#i.b`, `c.a##i.b`), `if`/`in`, `noconstant`, `vce(robust)`/`robust` (HC1), `vce(cluster var1 [var2 ...])` (CR1 & Stata 18–19 multiway CGM), `vce(bootstrap, ...)`; stores `e(N)`, `e(N_clust)`, `e(mss)`, `e(df_m)`, `e(rss)`, `e(df_r)`, `e(r2)`, `e(r2_a)`, `e(F)`, `e(rmse)`, `e(rank)`, `e(vce)`, `e(vcetype)`, `e(clustvar)`, `e(cmd)`, `e(depvar)`, `e(model)`, `e(sample)`, and `r(table)` | [regress.md](specs/regress.md) |
| `areg` | `areg depvar indepvars [if] [in], absorb(var)` | Absorbed fixed-effects linear regression via within-group demeaning; `vce(ols\|robust\|cluster var)`; stores `e(N)`, `e(df_a)`, `e(df_m)`, `e(df_r)`, `e(r2)`, `e(r2_a)`, `e(rmse)`, `e(rss)`, `e(mss)`, `e(F)`, `e(absvar)`, `e(sample)` | [areg.md](specs/areg.md) |
| `xtreg` | `xtreg depvar indepvars [if] [in], fe \| re [theta vce(...)]` | Panel fixed-effects (`fe`, automatic panel-clustered VCE on `robust`, `e(r2_w)`/`e(N_g)`) and Swamy–Arora GLS random-effects (`re`, `e(sigma_u)`, `e(sigma_e)`, `e(rho)`, `e(r2_w)`/`e(r2_b)`/`e(r2_o)`) after `xtset` | — |
| `xtlogit` | `xtlogit depvar indepvars [if] [in], fe [or i() offset() vce(...)]` | Panel conditional fixed-effects logistic regression (`fe`) after `xtset` | — |
| `xtpoisson` | `xtpoisson depvar indepvars [if] [in] [, fe re irr exposure() offset() i() noconstant vce(...)]` | Panel conditional fixed-effects (`fe`) and Gamma random-effects (`re`) Poisson regression after `xtset` | — |
| `newey` | `newey depvar [indepvars] [weight] [if] [in], lag(#) [noconstant]` | OLS with Newey–West (1987) HAC standard errors after `tsset`/`xtset` | — |
| `prais` | `prais depvar [indepvars] [if] [in] [, corc twostep rhotype() noconstant vce(robust)]` | Prais–Winsten and Cochrane–Orcutt AR(1) GLS regression with `e(rho)`, `e(dw_0)`, and `e(dw)` | — |
| `sureg` / `mvreg` | `sureg (eq1) (eq2) ... [, isure small dfk dfk2 corr]`, `mvreg depvars = indepvars [, noconstant corr]` | Zellner's seemingly unrelated regressions (FGLS & iterated `isure`) and multivariate OLS (`mvreg`), `e(Sigma)`, and Breusch–Pagan independence test | — |
| `ivregress` | `ivregress 2sls depvar exog (endog = instr) [if] [in] [, vce(...) small]` | Two-stage least squares IV regression with large-sample and `, small` CR1/HC1 inference | [ivregress.md](specs/ivregress.md) |
| `rreg` | `rreg depvar indepvars [if] [in] [, tolerance(#) iterate(#) genwt(var)]` | Robust regression (Cook's D screening + Huber & Tukey biweight IRLS) | — |
| `estat` / `hausman` | `estat hettest`, `estat vif`, `estat dwatson`, `estat bgodfrey [, lags(#)]`, `estat durbina [, lags(#) nomiss0]`, `estat gof`, `estat icc`, `hausman m1 m2` | Breusch–Pagan/Cook–Weisberg heteroskedasticity, VIF, Durbin–Watson, Breusch–Godfrey LM & Durbin's alternative autocorrelation, binary/Poisson goodness-of-fit (`gof`), mixed-model `icc`, and Hausman specification tests | — |
| `logit` / `probit` / `cloglog` | `logit depvar [indepvars]`, `probit ...`, `cloglog ...` | Binary MLE (logit, probit, complementary log-log) with `noconstant`, `vce(oim\|robust\|cluster var)`; stores `e(N)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(r2_p)`, `e(df_m)`, `e(converged)`, `e(cmd)`, `e(sample)` | [logit-probit.md](specs/logit-probit.md) |
| `poisson` | `poisson depvar [indepvars] [weight] [if] [in] [, irr exposure() offset() noconstant vce(...)]` | Poisson count MLE with `exposure()`/`offset()`, `irr`, OIM/robust/cluster VCE, `predict`, `margins`, and `mi impute poisson` | — |
| `ologit` | `ologit depvar [indepvars] [weight] [if] [in] [, or offset() vce(...)]` | Ordered logistic MLE with `/cut1`..`/cutK`, OIM/robust/cluster VCE, and `predict ..., outcome(#)` | — |
| `oprobit` | `oprobit depvar [indepvars] [weight] [if] [in] [, offset() vce(...)]` | Ordered probit MLE with `/cut1`..`/cutK`, OIM/robust/cluster VCE, and `predict ..., outcome(#)` | — |
| `glm` | `glm depvar [indepvars] [weight] [if] [in] [, family() link() eform noconstant vce(...)]` | Generalized linear models (`gaussian`/`binomial`/`poisson`/`gamma` × `identity`/`logit`/`probit`/`log`) | — |
| `mlogit` | `mlogit depvar [indepvars] [weight] [if] [in] [, baseoutcome(#) rrr noconstant vce(...)]` | Multinomial logistic MLE with automatic/explicit `baseoutcome(#)`, `eq:var` indexing, OIM/robust/cluster VCE, and `predict ..., outcome(#)` | — |
| `clogit` | `clogit depvar [indepvars] [weight] [if] [in], group(varname) [strata() offset() or vce(...)]` | Conditional (fixed-effects) logistic regression via exact Krailo–Pike recursive likelihood; OIM/robust/cluster VCE, group-level weights, and replay (`clogit, or`) | — |
| `nbreg` | `nbreg depvar [indepvars] [weight] [if] [in] [, irr exposure() offset() noconstant vce(...)]` | Negative binomial (NB2) count MLE with `/lnalpha`, `e(alpha)`, LR test of `alpha=0`, and OIM/robust/cluster VCE | — |
| `tobit` | `tobit depvar [indepvars] [weight] [if] [in] [, ll[(#)] ul[(#)] noconstant vce(...)]` | Left/right censored normal MLE with `/sigma`, censoring counts `e(N_unc)`/`e(N_lc)`/`e(N_rc)`, and OIM/robust/cluster VCE | — |
| `truncreg` | `truncreg depvar [indepvars] [if] [in] [, ll(#) ul(#) noconstant vce(...)]` | Truncated normal linear MLE with `/sigma`, `e(N_bf)`, and OIM/robust/cluster VCE | — |
| `zip` / `zinb` | `zip depvar [indepvars], inflate(varlist \| _cons) [probit exposure() offset() irr vce(...)]`, `zinb ...` | Zero-inflated Poisson (`zip`) and negative binomial NB2 (`zinb`, with `/lnalpha`, `e(alpha)`) MLE (logit or probit inflation) | — |
| `heckman` | `heckman depvar [indepvars] [if] [in], select([depvar_s =] varlist_s) [twostep noconstant vce(...)]` | Heckman sample-selection model: full MLE (`/athrho`, `/lnsigma`, `e(rho)`, `e(sigma)`, `e(lambda)`) and Heckman (1979) two-step with exact two-step VCE | — |
| `stset` / `stcox` / `sts test` | `stset timevar, failure(failvar)`, `stcox indepvars [, breslow efron nohr vce(...)]`, `sts test var [, logrank wilcoxon tware strata()]` | Survival setup (`_st`, `_d`, `_t`, `_t0`), Cox PH partial-likelihood MLE (Breslow & Efron ties, Lin–Wei robust/cluster VCE), and log-rank / Wilcoxon / Tarone–Ware / stratified survivor equality tests | — |
| `mixed` / `xtmixed` / `melogit` / `mepoisson` | `mixed depvar [indepvars] \|\| groupvar: [re_vars] [, reml mle]`, `melogit`/`mepoisson depvar [indepvars] \|\| groupvar: [, or irr exposure() offset() vce(...)]` | Linear mixed-effects (ML/REML via Woodbury), multilevel logistic (15-pt GH quadrature, `estat icc`), and multilevel Poisson (adaptive Gauss–Hermite quadrature `mvaghermite`) | — |
| `xtivreg` | `xtivreg depvar [exog] (endog = instr) [if] [in], fe` | Within-panel fixed-effects 2SLS instrumental variables (`e(sigma_u)`, `e(sigma_e)`, `e(rho)`) | — |
| `svyset` / `svy:` | `svyset [psu] [pweight=w] [, strata(s)]`, `svy [, subpop(...)]: regress\|logit\|logistic\|probit\|poisson\|mean\|total\|proportion ...` | Survey design declaration, Taylor-linearized stratified PSU variance estimation, subpopulation analysis (`subpop(var [if])`), adjusted Wald `e(F)` | — |
| `teffects` | `teffects (ra\|ipw\|aipw) (ovar [omvars] [, linear\|logit\|probit\|poisson]) (tvar [tmvars] [, logit\|probit]) [, ate atet pomeans]` | Regression adjustment, inverse-probability weighting (Hájek), and doubly-robust augmented IPW with exact stacked estimating-equation (GMM) robust VCE | — |
| `didregress` / `xtdidregress` | `didregress (ovar [covars]) (tvar), group(gvar) time(tvar)` | Two-way fixed-effects difference-in-differences with group-clustered robust SEs (`e(N_ctrl)`, `e(N_trt)`, `e(N_clust)`) | — |
| `factor` / `alpha` | `factor varlist [, pcf factors(#) mineigen(#)]` + `predict`, `alpha varlist [, std item asis casewise gen()]` | Principal-component factor analysis (eigenvalues, loadings, Bartlett LR test, regression factor scores) and Cronbach's alpha scale reliability | — |
| `dfuller` / `pperron` / `varsoc` / `var` | `dfuller`/`pperron var [, lags(#) trend noconstant drift]`, `varsoc varlist [, maxlag(#) lutstats]`, `var varlist [, lags(1/p)]` | Augmented Dickey–Fuller & Phillips–Perron unit-root tests (MacKinnon p-values), VAR lag-order selection, and multivariate VAR estimation | — |
| `predict` | `predict [type] newvar [if] [in] [, pr n ir xb residuals outcome(#)]` | Postestimation after `regress`/`areg`/`logit`/`probit`/`poisson`/`nbreg`/`ologit`/`mlogit`/`tobit`/`heckman`/`stcox`/`mixed` plus automatic dispatch to user-written `e(predict)` ado programs (e.g. `targetree_p`): predicted probabilities/counts/outcomes (`pr`, `n`, `outcome(#)`), linear predictor (`xb`), and `residuals`; honors `if e(sample)` | [regress.md](specs/regress.md) |
| `lincom` | `lincom exp [, level(#) or eform]` | Linear combinations of active estimation coefficients using full VCE; stores `r(estimate)`, `r(se)`, `r(t)`/`r(z)`, `r(df)`, `r(p)`, `r(lb)`, `r(ub)`, `r(level)` | [test-lincom.md](specs/test-lincom.md) |
| `test` | `test varlist`, `test exp = exp`, `test (...) (...)` | Single and joint Wald F (`regress`/`areg`) and chi2 (`logit`/`probit`) tests; stores `r(F)`/`r(chi2)`, `r(df)`, `r(df_r)`, `r(p)` | [test-lincom.md](specs/test-lincom.md) |
| `nlcom` / `testnl` | `nlcom (name: exp) [, post level(#)]`, `testnl exp1 = exp2` | Delta-method nonlinear combinations (`r(b)`, `r(V)`) and nonlinear Wald chi2 tests (`r(chi2)`, `r(df)`, `r(p)`) | — |
| `ranksum` / `signrank` / `kwallis` / `spearman` / `ktau` / `sdtest` / `robvar` / `sktest` / `swilk` / `sfrancia` / `ksmirnov` / `oneway` | `ranksum`, `signrank`, `kwallis`, `spearman`, `ktau`, `sdtest`, `robvar`, `sktest`, `swilk`, `sfrancia`, `ksmirnov`, `oneway` | Wilcoxon/Mann–Whitney, Kruskal–Wallis, Spearman's $\rho$, Kendall's $\tau_a$/$\tau_b$, `sdtest`, Levene/Brown–Forsythe `robvar` (`W0`/`W50`/`W10`), `sktest`, `swilk`/`sfrancia`, `ksmirnov`, and one-way ANOVA | — |
| `ttest` | `ttest var == #`, `ttest var, by(grp) [unequal\|welch]` | One-sample and two-sample equal/Welch t-tests; stores `r(N_1)`, `r(N_2)`, `r(mu_1)`, `r(mu_2)`, `r(sd_1)`, `r(sd_2)`, `r(se)`, `r(t)`, `r(df_t)` | [ttest-tabstat-rng.md](specs/ttest-tabstat-rng.md) |
| `prtest` | `prtest var == #`, `prtest var, by(grp)` | One-sample and two-sample proportion z-tests; stores `r(N)`, `r(P)`, `r(N_1)`, `r(N_2)`, `r(P_1)`, `r(P_2)`, `r(z)`, `r(p)`, `r(p_l)`, `r(p_u)` | [prtest.md](specs/prtest.md) |
| `estimates` / `_estimates` / `est_expand` | `estimates store\|restore\|drop\|clear\|dir\|save` (creating/cleaning `_est_<name>` sample variables), `_estimates hold\|unhold`, `est_expand` | [estimates-codebook.md](specs/estimates-codebook.md) |
| `codebook` | `codebook [varlist] [if] [in]` | Prints storage type, unique/missing counts, range, and mean | [estimates-codebook.md](specs/estimates-codebook.md) |
| `dtable` / `etable` | `dtable varlist [, export()]`, `etable [, estimates() export()]` | Renders descriptive balance tables and multi-model estimation tables with optional file export | [estimates-codebook.md](specs/estimates-codebook.md) |
| `tabstat` | `tabstat varlist [if] [in] [, statistics() by()]` | Summary statistics table (`n`/`count`, `mean`, `sd`, `variance`, `min`, `max`, `sum`, `median`/`p50`, `p10`/`p25`/`p75`/`p90`) | [ttest-tabstat-rng.md](specs/ttest-tabstat-rng.md) |
| `qreg` | `qreg depvar [indepvars] [if] [in] [, quantile(#)]` | Quantile regression (IRLS) with Koenker–Bassett SEs | — |
| `margins` | `margins [marginlist] [, dydx(varlist) at(...) atmeans]` | Average and at-means marginal effects (`dydx`, exact factor discrete changes vs continuous derivatives) and predictive margins with delta-method SEs | — |
| `loneway` | `loneway depvar groupvar [if] [in]` | Large one-way ANOVA with intraclass correlation (`r(rho)`, `r(sd_b)`, `r(sd_w)`) | — |
| `power twomeans` | `power twomeans m1 [m2] [, diff() sd() power() alpha() n() k1() k2() m1() m2() rho() cluster]` | Unclustered and cluster-randomized two-sample means power & sample size | — |
| `mi` suite | `mi set (wide\|mlong\|flong)`, `mi register`, `mi query`, `mi describe`, `mi unset`, `mi passive`, `mi impute (regress\|pmm\|logit\|poisson\|ologit\|mlogit\|mvn\|monotone\|chained)` with `by()`, `mi estimate`, `mi convert`, `mi extract`, `mi test`, `mi xeq` | Full Stata multiple imputation workflow with Rubin's Rules, Barnard–Rubin df, Li et al. (1991) `mi test`, MVN MCMC data augmentation, and style conversion | — |
| `ipolate` | `[by varlist:] ipolate yvar xvar [if] [in], generate(newvar) [epolate]` | Linear interpolation/extrapolation of missing values with duplicate-`x` averaging and `by` support | — |
| `_pctile` | `_pctile varname [weight] [if] [in] [, percentiles(numlist) nquantiles(#)]` | Computes exact Stata percentiles stored in `r(r1)`..`r(rk)` (unlocks unmodified SSC `winsor2.ado`) | — |

## 4. Programming, control flow, and output

| Construct / Command | Forms & notes | Spec |
| --- | --- | --- |
| `local` / `global` | `local`/`global name value` (Stata outer-quote stripping preserving inner quotes), `= exp`, `: ext_fn` (incl. `: environment`, `: label`, `: word`, `: list`, `: subinstr`); nested local expansion (`` `a`i'' ``), inline expressions (`` `=exp' ``), `$name`, `${name}` | [programming-primitives.md](specs/programming-primitives.md) |
| `postfile` / `post` / `postclose` | `postfile handle varlist using file [, replace]`, `post handle (exp) ...`, `postclose handle` | Accumulates scalar results into a `.dta` dataset | [postfile.md](specs/postfile.md) |
| `frame` / `frames` / `cwf` / `pwf` | `frame create name [varlist]`, `frame post name (exp) ...`, `frame change`/`cwf`, `frame copy`, `frame drop`, `frame dir`, `frames reset`, `frame name: cmd`, `frame name: { ... }` / `frame name: foreach/if/while ... {` | Multi-frame datasets in memory | — |
| `bootstrap` / `simulate` / `bsample` / `statsby` / `rolling` | `bootstrap ... : cmd`, `regress ..., vce(bootstrap, ...)`, `bsample`, `simulate ... : cmd`, `statsby [exp_list], by(varlist) : cmd`, `rolling [exp_list], window(#) [recursive rrecursive keep()] : cmd` | Nonparametric/clustered/stratified bootstrap VCE, in-place resampling, Monte Carlo simulation, grouped `statsby`, & rolling/recursive time-series estimation | — |
| `scalar` | `scalar [define] name = exp`, `scalar drop { _all \| names }`, `scalar list\|dir` | [programming-primitives.md](specs/programming-primitives.md) |
| `svmat` / `unab` | `svmat [type] A [, names(col\|eqcol\|matcol\|stub)]`, `unab lmac : varlist` | Converts matrices to dataset variables and expands unabbreviated varlists into locals (unlocks unmodified SSC `regsave.ado`) | — |
| `tempfile` / `tempvar` / `tempname` | Allocates unique temporary file paths (auto-cleaned on exit), variable names, and scalar/matrix names | [programming-primitives.md](specs/programming-primitives.md) |
| `if` / `else if` / `else` | Block conditionals (`{ ... }`, incl. `if(` / `else if(` without space and single-line `if cond foreach ... {`) and single-line `if cond cmd` / `else cmd` | — |
| `foreach` | `foreach v in list`, `of local`/`loc`, `of global`/`glo`, `of varlist`/`varl`, `of numlist`/`numl`, `of newlist`/`newl` | — |
| `forvalues` | `forval` — numeric ranges (`a/b`, `a(step)b`, `a b : c`, `a b to c`) | — |
| `while` | `while exp { ... }` with `break`/`continue` and iteration guard | [programming-primitives.md](specs/programming-primitives.md) |
| `program` / `syntax` / `args` / `mark` / `markout` / `marksample` / `char` / `return` / `ereturn` / `sreturn` | `program [define] name [, rclass eclass sclass]` ... `end`, `program drop`, `syntax` (`varlist`/`varname`/`newvarname`/`newvarlist`/`namelist`/`anything` with `min=`/`max=`/`name=`, `using`/`using/`, `[if]`, `[in]`, `[aw pw iw/]`, typed/default/required/optional options including `int`/`integer`/`real`/`cilevel`/`string`), `args`, `mark`/`markout` (incl. 0-obs datasets)/`marksample`, `char`, `restore, not\|preserve`, `confirm new variable`, prefixed block openers (`quietly if ... {`), `return hidden`, `ereturn post` / `ereturn matrix` (immediately visible in `e()`), `_get_diopts`, `_coef_table_header`, `_coef_table`, `_dots`, `_xtreg_chk_cl2`, `._tab` table objects, `estat` dispatch to `e(estat_cmd)`, `outsheet`, `filefilter`, `describe using`, `move`, `order ..., before()\|after()`, `levels` (unlocks unmodified SSC packages including `estout`/`esttab` v2.1.4, `winsor2`, `distinct`, `simsum`, `regsave`, `regsave_tbl`, `texsave`, `appendfile`, `tidy`, `targetree`, `irw`, `clspl2`, and `csdid2`) | [syntax.md](specs/syntax.md) |
| `break` / `continue` | Loop control inside `foreach` / `forvalues` | — |
| `assert` / `_assert` | `assert` / `_assert exp [if] [in] [, rc(#) msg("...")]` — verifies row-wise or scalar condition | — |
| `display` | `di` — evaluates scalar expressions, mixed string/expression items, and case-sensitive `_n` / `_newline` / `_n(k)` directives (`_N` remains observation count) | — |
| `do` / `run` / `include` | Nested script execution with nesting depth limit | — |
| `exit` | `exit [exp] [, clear]` — evaluates exit status expressions (e.g. `exit _rc`) and propagates typed Stata return codes to `capture` | — |
| `log` | `log using file [, replace append text smcl name()]`, `log close [name \| _all]` | — |
| `version` | `version`, `version #`, `version #: command`; `--stata-version` CLI flag (default `19`) | [version.md](specs/version.md) |
| Prefixes | `capture`/`cap` (bare `cap` resets `_rc = 0`), `quietly`/`qui`, `noisily`/`noi` (including colon forms `qui:`, `cap:`, `noi:`), `by`, `bysort`/`bys` (supports `generate`, `replace`, `egen`, `ipolate`, `summarize`, `tabulate`, `count`, `list`, `correlate`, `pwcorr`, `regress`, `tabstat`, `ttest`, `drop`, `keep`, `assert`) | — |
| Comments, continuations & delimiters | `*`, `//`, `/* ... */` (multi-line), `///` line continuations, compound double quotes `` `"..."' ``, `#delimit ;` / `#d;` / `#delimit cr` | — |
| `matrix` / `mat_capp` | `matrix [define] A = expr` (`J()`, `I()`, `nullmat()`, `diag()`, `vecdiag()`, `syminv()`, transpose `'`, slicing `M[r,c]`, `,` hcat, `\` vcat, arithmetic), `M[r,c] = val`, `rownames`/`colnames`/`roweq`/`coleq`, `rename`, `drop`, `list`, `dir`, `mat_capp`, plus `rowsof()`, `colsof()`, `el()`, `rownumb()`, `colnumb()`, `diag0cnt()`, `matmissing()`, `mreldif()` | — |
| `mata:` | `mata:` ... `end`, `mata: expr`, `mata <func_header> { ... }` (inside loops), `run file.mata` | Tree-walking Mata interpreter (`src/mata/`): functions (optional `function` keyword & optional `\|` params, type-defaulted omitted optional params, postfix vs prefix `++`/`--` value semantics, `&&`/`\|\|` operators, `%21x` hex float literals, ternary `?:` with `\` joins), `struct`s, `external` global slot bindings, classes/inheritance (`extends`, `virtual`/`final`, `Class::method`, `public:`/`private:`/`protected:`, `this`), `(void)` discard casts, `::name()` global-scope calls, implicit multiplication after transpose (`X'X`, `e'e`), string duplication (`n * "s"` / `"s" * n`), general live-aliased pointers (`&var`, `&expr`, `*p`, `p->field`, `NULL`, `(*f)(args)`, pointer fields defaulting to `NULL`) and pointer matrices (`J(r,c,NULL)`), `asarray_*()` functions and built-in `class AssociativeArray`, `findexternal()`/`crexternal()`/`rmexternal()`/`classname()`/`setbreakintr()`, `[| |]` range subscripts, copy-out pass-by-reference, Stata macro expansion inside `mata:` blocks, broadcasting colon ops, non-elementwise `==`/`!=` returning `0`/`1` on mismatched dimensions, truncating `..`/`::` range operators, complex matrices (`1i`, `C()` scalar broadcast, `Re()`, `Im()`, `Conj()`, `arg()`, `^`/`:^`, `J()`/`sum()`/`colsum()`/`rowsum()`/`select()`, subscript assignment, radix-2 Cooley–Tukey `fft()`/`invfft()`), `invsym()`/`luinv()`/`cholinv()`/`pinv()`/`inv()`, `cholesky()`/`det()`/full `m x m` `qrd()`/`symeigensystem()`/`symeigenvalues()`/`svd()`/`fullsvd()`/`svdsv()`/`norm()`/`cholsolve()`/`lusolve()`, `vec()`/`rowshape()`/`colshape()`/`lowertriangle()`/`uppertriangle()`/`e()`, `cross()`/`quadcross()`/`crossdev()`/`quadcrossdev()`, `order()`/`sort()`/`invorder()`/`_collate()`/`uniqrows()`/`select()`/`selectindex()`/`minindex()`/`maxindex()`/`panelsetup()`/`panelsum()`/`panelsubmatrix()`, `range()`/`rangen()`/`minmax()`/`colminmax()`/`colmissing()`/`quadsum()`/`quadcolsum()`/`quadrowsum()`/`runningsum()`/`quadrunningsum()`/`round(x [, unit])`/`epsilon()`/`maxdouble()`/`mindouble()`/`smallestdouble()`/`hash1()`/`reldif()`/`mreldif()`, `comb()`/`gamma()`/`lngamma()`/`lnfactorial()`/`ibeta()`/`betaden()`/`sin()`/`cos()`/`tan()`/`asin()`/`acos()`/`atan()`/`atan2(x, y)`/`uniform()`/`unorder()`, `inbase()`/`frombase()`, `any()`/`all()`/`anyof()`/`allof()`/`hasmissing()`/`iscomplex()`/`ispointer()`/`stataversion()`/`eltype()`/`orgtype()`/`missingof()`/`isfleeting()`, `st_data()`/`st_sdata()`/`st_store()` (3- and 4-arg `selectvar`)/`st_sstore()`/`st_view()`/`st_addvar()`/`_st_addvar()`/`st_addobs()`/`st_varindex()`/`_st_varindex()`/`st_vartype()`/`st_varformat()`/`st_varlabel()`/`st_varvaluelabel()`/`st_vlexists()`/`st_macroexpand()`/`st_matrix()` (with stripes)/`st_numscalar()`/`st_local()`/`st_global()`/`st_tempfilename()`/`st_tempname()`/`findfile()`/`stata()`/`_stata()`, Mata-style `sprintf()` (incl. missing `.` formatting)/`printf()`/`errprintf()`/`display()`/`displayflush()`/`liststruct()`/`assert()`, `tokens()`/`invtokens()`/`token*()`/`char()`/`uchar()`/`ascii()`/`substr()`/`strpos()`/`regex*()`/`ustrregex*()` (incl. case-insensitive `noc`), sandbox-respecting file/path I/O, and single-equation `d2` `moptimize()`. Verified against unmodified `csdid2`, `worldbank/pip` (7/7), `knearest`, **90/90** `benjann/moremata`, `sergiocorreia/ftools` (12/12 `ValidateFactor` + 8/8 `nested_within`), `benjann/colrspace` (220/220 round-trips), **31/31** `markstat` v2 helpers, **9/9** `pretest` modules + `_pretest_kappa`, `mittag-leffler` `mlf()` (4/4 analytical identities to `1e-12`), `targetree` (`tests/certify.do` + all 6 README confusion matrices), and `stata-clspl2` (all 3 `pyclsp 5.1.0` reference models to `1e-15` + `clspl2.ado`). Not yet implemented: `.mlib` binaries, non-symmetric `eigensystem()`, general `optimize()`, `uniformseed()` (legacy KISS RNG), and multi-equation/`d0`/`d1`/`lf`/`gf` `moptimize()`. | — |
| `file` | `file open\|read\|write\|seek\|close` (validated Stata `file write` items: quoted/compound strings, `%fmt (exp)`, `_n`/`_tab`/`_skip`/`_col`/`_page`, rejecting bare invalid tokens with rc 198; `r(eof)` and `r(loc)`) | — |
| `tokenize` / `gettoken` / `macro` / `c_local` / `numlist` | `tokenize`, `gettoken` (`parse`/`bind`/`qed`/`match`/`quotes`), `macro shift\|drop`, `c_local`, `numlist`, `_on_colon_parse`, `_parse comma`, `_return hold\|restore`, `_getfilename`, `error`, `: list` / `: word` / `: subinstr` / `: length` / `: piece` / `: di` / `: rowname[s]` / `: roweq` / `: colname[s]` / `: coleq` / `: rowfullname[s]` / `: colfullname[s]` | — |
| `which` / `help` | `which cmd` resolves built-ins/programs/`.ado` files on `adopath`; `help <cmd>` (and CLI `dodo --help <cmd>` / `dodo help <cmd> [--open]`) shows Dodo syntax and official Stata 19 manual URLs | — |
| Graphics (headless SVG) | `histogram`, `scatter`, `line`, `tsline`, `twoway (scatter\|line\|connected\|bar)`, `graph export file.svg [, replace]`, `saving(file.svg, replace)` | Pure-Rust headless SVG renderer (works without `--allow-gui-noop`); unsupported formats/plot types still gracefully skip when `--allow-gui-noop` is passed | — |
| CLI, REPL, safety & packages | `dodo run`, `dodo repl`, `dodo help <cmd>` / `dodo --help <cmd>`, `dodo init --project`, `dodo-config.toml` (`[project]`, `[runtime]`, `[packages]` + `adopath` / `[[packages.community]]`), `dodo pkg list`, `dodo pkg sync` (SSC, GitHub, local `.ado` packages loaded as-is), `--config`, `--stata-version 19`, `--ignore-cd`, `--allow-gui-noop`, `--sandbox`, `--max-obs`, `--max-loop-iters`, `--timeout-secs` | [project-config.md](specs/project-config.md) |

## 5. Expressions, operators, and functions

- **Operators (`[U] 13.2.5` precedence):** `!`/`~`, `^`, unary `-`/`+`, `/` and `*` (including string duplication `"a" * 3`), `-` and `+` (including string concatenation), relational (`!=`/`~=`, `>`, `<`, `<=`, `>=`, `==` with Stata missing ordering `finite < . < .a < ... < .z`), `&`, `|` (missing values are truthy per `[U] 13.2.4`).
- **System variables & accessors:** `_n`, `_N`, `_rc`, `_b[term]` (including `eq:var` and `/aux`), `_se[term]`, variable subscripts `var[expr]`, `replay()`, `scalar()`, `c(username)`, `c(pwd)`, `c(tmpdir)`, `c(stata_version)`, `c(version)`, `c(os)`, `c(rc)`, `c(flavor)`, `c(maxvar)`, `c(bit)`, `c(current_date)`, `c(current_time)`, `c(maxdouble)`/`c(mindouble)`/etc., `r(name)`, `r(mat)[r,c]`, `e(name)`, `e(mat)[r,c]`, `e(sample)`, `s(name)`.
- **Functions:** `cond()`, `missing()`, `inlist()`, `inrange()`, `reldif()`, `mreldif()`, `sum()` (running sum in `generate`), `ln()`/`log()`, `log10()`, `exp()`, `invlogit()`, `logit()`, `cloglog()`, `invcloglog()`, `sin()`/`cos()`/`tan()`/`asin()`/`acos()`/`atan()`/`atan2()`/`sinh()`/`cosh()`/`tanh()`/`asinh()`/`acosh()`/`atanh()`, `sqrt()`, `abs()`, `floor()`, `ceil()`, `round()`, `int()`, `mod()`, `sign()`, `float()`, `min()`, `max()` (missing-ignoring per Stata), `normal()`, `invnormal()`, `normprob()`, `ttail()`, `tprob()`, `invt()`, `invttail()`, `chi2tail()`, `runiform()`, `rnormal()`, `rbinomial()`, `strlen()`, `ustrlen()`, `strlower()`/`ustrlower()`, `strupper()`/`ustrupper()`, `proper()`/`strproper()`/`ustrtitle()`, `strtrim()`/`ustrtrim()`, `strltrim()`/`ustrltrim()`, `strrtrim()`/`ustrrtrim()`, `stritrim()`/`ustritrim()`, `char()`, `uchar()`, `fileexists()`, `substr()`, `strpos()`, `subinstr()`, `word()`, `wordcount()`, `regexm()`/`regexs()`/`regexr()`/`ustrregex*()` (incl. case-insensitive `noc`), `real()`, `string(x [, fmt])` (incl. `%td`/`%tm`/`%tq` date formatting), date/time functions `td()`/`tm()`/`tq()`/`mdy()`/`ym()`/`yq()`/`date()`/`mofd()`/`dofm()`/`qofd()`/`dofq()`/`yofd()`/`year()`/`month()`/`day()`/`quarter()`/`dow()`/`tin()`/`twithin()`.

## 6. Currently accepted as no-op stubs

These commands are parsed and succeed without side effects so corpus scripts
can execute past them; full implementations are tracked in
[roadmap.md](roadmap.md):

- `notes` / `note` / `notes:` / `note:`
- Interactive GUI & non-SVG graph commands (`browse`, `edit`, `kdensity`, `help`, `avplots`, `rvfplot`, `marginsplot`, `graph export *.pdf|*.png`) when `--allow-gui-noop` is passed (otherwise rejected with a clear error)

## 7. Return codes, confidence levels, and random numbers

- **Return codes (`_rc`):** errors carry a typed Stata return code (`src/errors.rs`), so
  `capture foobar` sets `_rc = 199`, `capture assert ...` sets `9`, `capture error N` sets `N`,
  a missing variable sets `111`, a missing file `601`; untagged errors are classified like
  Stata (falling back to `198`).
- **Confidence level & coefficient tables:** `level(#)` (validated to 10–99.99, rc 198 otherwise)
  and `set level #` are honoured by the shared coefficient table (`t`/`z`, `P>|t|`/`P>|z|`, CIs,
  and eform skipping ancillary `/` parameters) across `regress`, `logit`, `probit`, `poisson`,
  `xtreg`, `areg`, `qreg`, `rreg`, `ivregress`, `newey`, `ologit`, `oprobit`, `mlogit`, `nbreg`,
  `tobit`, `stcox`, `xtlogit`, `xtpoisson`, `truncreg`, `clogit`, `zip`, `zinb`, `glm`, and
  `heckman`. Result-changing options that are not implemented (`_pctile, altdef`,
  `estat bgodfrey, small|nomiss0`, `estat durbinalt, small|robust`, `var, small`, `xtivreg, small`,
  `ranksum, exact`, `ksmirnov, exact`) now fail loudly instead of being silently ignored.
- **Weights, abbreviations, and `contract`:** `summarize` supports `fweight`/`iweight`/`aweight`/`pweight`
  (and `detail` with `fweight`); `logit` supports `fweight`/`iweight`/`pweight`; `tabulate` supports
  `fweight` (one-way, two-way with `chi2`, and `summarize()`, rejecting non-integer/negative weights
  with rc 401/402 and other weight types with rc 101); `contract, nomiss` drops missing key rows;
  unique case-insensitive variable abbreviations and wildcards resolve across varlists.
- **Option parsing, diagnostics, and table exports:** `src/interpreter/options.rs` provides a
  shared `ParsedOptions` / `VcePolicy` parser rejecting unconsumed options with rc 198 (used by
  23 estimation commands in `src/interpreter/estimation.rs` and `estat hettest`). `estat hettest`
  supports `rhs`, `iid` (Koenker $N \cdot R^2$), `normal`, and optional explicit varlists (rejecting
  unknown/conflicting options with rc 198). `etable, showstars` uses Stata's two-level default
  (`** p<.01, * p<.05`), emitting `showstarsnote` on stdout as well as `.txt`, `.xlsx`, and
  `.docx` exports (pure-Rust `zip` deflate, no `zstd-sys` dependency).
- **Random numbers:** the default generator is Stata's 64-bit Mersenne Twister (`src/rng.rs`).
  `runiform()` after `set seed #` reproduces Stata bit for bit; the values printed in the
  Stata 19 `[R] set seed` entry (seed 123456789 and seed 472195) are unit-tested. Functions
  built on top of it (`rnormal()`, `rbinomial()`, bootstrap resampling, `mi impute` draws) use
  Dodo's own transforms of that stream, so they are reproducible but do **not** match Stata's values.
